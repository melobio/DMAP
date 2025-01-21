
import json
import time
import logging
import os
import uuid
import base64
from uuid import uuid4
from dataclasses import dataclass, field, asdict
from typing import Dict, Any, List
from redis import Redis
from fastapi import WebSocket

from config import config
from static import REDIS_KEYS_PREFIX, ActionType
from utils import Singleton, timer, get_current_datetime_str
from logic.alphatool_sdk import AlphaTool
from logic.vlm_sdk import VLM_SDK


logger = logging.getLogger(__name__)

IMAGE_PATH = '/reference_data/images/'
# IMAGE_PATH = '../images/'

# retry times
RETRY_TIMES = 2
# polling run status interval, seconds
CHECK_INTERVAL = 1
# Exception machine status
EXCEPTION_STATUS = (
    'failed',
    'blocked-by-open-door'
)
# actions to handle exception
ISSUE_TYPE_ACTION_MAPPING = {
    'type1': 'redo',
    'type2': 'stop',
}
# redis key prefix
EXPERIMENT_KEY_PREFIX = REDIS_KEYS_PREFIX['experiment']


class MachineStatus:
    IDLE_STATUS = ('idle', )
    PAUSED_STATUS = ('paused', )
    DOING_STATUS = ('running', 'finishing')
    EXCEPTION_STATUS = ('blocked-by-open-door', 'failed')
    STABLE_STATUS = ('stopped', 'succeeded')


class ExperimentException(Exception):
    pass


@dataclass
class Experiment(object):
    """Experiment dataclass"""

    # conversation id
    conversation_uuid: str
    uuid: str = field(default_factory=lambda: uuid4().hex)
    name: str = 'New Experiment'
    experiment_type: str = 'alphatool'
    create_time: str = field(default_factory=get_current_datetime_str)
    update_time: str = field(default_factory=get_current_datetime_str)
    # alphatool connection info
    alphatool_baseurl: str = config['ALPHATOOL_BASEURL']
    # jetson service baseurl
    jetson_baseurl: str = config['JETSON_BASEURL']

    # experiment protocols
    protocols: List[List[str]] = field(default_factory=list)
    # experiment panels
    panel_list: List[List[int]] = field(default_factory=list)
    # experiment runs
    runs: List[Dict] = field(default_factory=list)

    # current protocol
    current_protocol_index: int = 0
    # current run info
    current_run: Dict = field(default_factory=dict)
    status: str = 'idle'

    @property
    def sdk(self) -> AlphaTool:
        return AlphaTool(self.alphatool_baseurl)

    @property
    def vlm_sdk(self) -> VLM_SDK:
        return VLM_SDK(self.jetson_baseurl)

    def asdict(self) -> Dict[str, Any]:
        """asdict: convert dataclass to dictionary"""
        return asdict(self)

    def get_current_run(self) -> str:
        """Get current run id"""
        resp = self.sdk.get_current_run()
        current_run_id = resp['data']['current']['id']
        return current_run_id


class ExperimentManager(metaclass=Singleton):
    """
    Run experiment
    1. Check the machine status: if there is a running run, stop the current run.
    - Execute the pre-checking task ** the number of protocols to be checked is the same as the number of protocols to be experimented with, specified by current_protocol_index.
    2. Cyclic execution of the protocols of the experiment steps
        1. create Protocol, and save protocol information, protocol_id -- protocol_info
        2. create Run, and save run information run_id -- run_info
            1. While True: Run the action of Run -- current_action_index
            2. Polling to check machine state: current_action_index
                Current action index: currentCommandIndex
                status:
                    idle
                    running
                    pause-requested
                    paused
                    stop-requested
                    stopped
                    failed
                    finishing
                    succeeded
                    blocked-by-open-door
            3. After checking that the action is paused, send the current status information to the detection service.
            4. handle according to the returned comparison table of exception status and handling method
            5. after processing retry_times and still failed to exit and report errors, otherwise go to the next action
    """

    def __init__(self, redis_conn: Redis) -> None:
        self.redis_conn = redis_conn
        self.ws_connections: Dict[str, WebSocket] = {}
        self.conversations = {}
        self.load_experiments()

    def load_experiments(self):
        """read redis for all experiments data"""
        experiment_uuids = self.redis_conn.keys(
            EXPERIMENT_KEY_PREFIX + '*'
        )  # type: Any
        for e_uuid in experiment_uuids:
            experiment_info = self.redis_conn.get(e_uuid)  # type: Any
            experiment = Experiment(**json.loads(experiment_info))
            self.conversations[experiment.conversation_uuid] = experiment

    def save_experiment(self, experiment: Experiment):
        """save experiment into redis"""
        experiment.update_time = get_current_datetime_str()
        self.redis_conn.set(
            EXPERIMENT_KEY_PREFIX + experiment.uuid,
            json.dumps(experiment.asdict()),
        )

    def set_ws_conn(self, conversation_uuid: str, ws: WebSocket):
        """Set websocket connection with conversation id"""
        self.ws_connections[conversation_uuid] = ws

    def get_ws_conn(self, conversation_uuid: str):
        """Get websocket connection with conversation id"""
        return self.ws_connections.get(conversation_uuid)

    def load_experiment(self, experiment_uuid: str):
        """read redis experiment data -> experiment object"""
        experiment_info = self.redis_conn.get(
            EXPERIMENT_KEY_PREFIX + experiment_uuid
        )  # type: Any
        experiment = Experiment(**json.loads(experiment_info))
        return experiment

    def get_experiment_by_conversation(self, conversation_uuid: str):
        """Get experiment by conversation uuid"""
        experiment = self.conversations.get(conversation_uuid)
        if not experiment:
            experiment = Experiment(conversation_uuid=conversation_uuid)
            self.save_experiment(experiment)
            self.conversations[conversation_uuid] = experiment
        return experiment

    def get_current_run_status(self, experiment: Experiment, run_id: str):
        """Get current run status and save redis"""
        run_info = experiment.sdk.get_run(run_id=run_id)['data']
        experiment.current_run = run_info
        experiment.status = run_info['status']
        self.save_experiment(experiment)
        return run_info

    def wait_until_done(
            self,
            experiment: Experiment,
            run_id: str | None = None,
            check_interval: float = CHECK_INTERVAL
    ):
        """Wait until the current run is done"""
        if not run_id:
            run_id = experiment.get_current_run()
        status = self.get_current_run_status(experiment, run_id)['status']
        logger.info(f"[wait_until_done] current_status: {status}")
        while status in MachineStatus.DOING_STATUS:
            # running
            logger.debug(f"[wait_until_done] sleep for {CHECK_INTERVAL}")
            time.sleep(check_interval)

            status = self.get_current_run_status(
                experiment, run_id
            )['status']
        logger.debug(f"[wait_until_done] current_status: {status}")
        return status

    def try_stop_current_run(self, experiment: Experiment):
        """Try to stop the current run"""
        resp = experiment.sdk.get_current_run()
        current = resp['data'].get('current')
        if current:
            if current['status'] in MachineStatus.IDLE_STATUS + MachineStatus.STABLE_STATUS + MachineStatus.EXCEPTION_STATUS:
                return True
            result = experiment.sdk.run_action(current['id'], ActionType.stop)
            experiment.current_run = {}
            self.save_experiment(experiment)
            return result.get('success')
        experiment.current_run = {}
        self.save_experiment(experiment)
        return True

    async def send_ws_data(
            self,
            ws: WebSocket,
            code: int,
            msg: str,
            experiment: Experiment,
            data_type: str,
            generating: bool = False,
            command_options: List[str] = [],
            state: str = 'continue',
    ):
        """Send websocket data: text or image data"""
        experiment_info = experiment.asdict()
        # protocols are not needed to send to frontend, too large
        experiment_info.pop('protocols')
        resp = {
            'responses': {
                'code': code,
                'response': '',
                'data': {
                    'content': msg,
                    # text or image
                    'type': data_type,
                    'experiment_info': experiment_info,
                    # whether the experiment is running, True means is running and doesn't need user command
                    'generating': generating,
                    'command_options': command_options,
                    'state': state,
                }
            }
        }
        # logger.info(f"[send_ws_data]: {resp}")
        await ws.send_json(resp)

    async def start_experiment(
            self,
            ws: WebSocket,
            experiment: Experiment,
            retry_times: int = RETRY_TIMES,
    ):
        """Resume experiment from protocol_index"""
        # Try to stop current experiment
        logger.info(f"try_stop_current_run: {experiment.uuid}")
        self.try_stop_current_run(experiment)

        # start from protocol_index
        start_protocol_index = experiment.current_protocol_index
        await self.send_ws_data(
            ws,
            200,
            "[STEP] Start Experiment",
            experiment,
            data_type="text",
            generating=True,
        )

        logger.info(f"ProtocolsCounts: {len(experiment.protocols)}")
        for _i, protocols in enumerate(experiment.protocols):
            if _i < start_protocol_index:
                logger.info(f"Current experiment start_protocol_index: {start_protocol_index}, skip {_i} protocol")
                continue
            logger.info(f"StartExperiment: {experiment.uuid}: {_i} protocol")
            experiment.current_protocol_index = _i
            self.save_experiment(experiment)
            for _j, protocol in enumerate(protocols):
                protocol_info = json.loads(protocol)
                # TODO: machine back to origin position
                self.wait_until_done(experiment)
                experiment.sdk.move_position('8', 0, 0, 0)

                # Initial board recognition and board analysis
                # TODO: 上面摄像头故障
                # await self.check_machine_status(ws, experiment, protocol_info, 0)
                # run protocol
                t1 = time.time()
                try:
                    # paused when encountered error
                    status = await self.run_protocol(
                        ws=ws,
                        experiment=experiment,
                        protocol=protocol,
                        retry_times=retry_times,
                    )
                except ExperimentException as e:
                    status = 'error'
                    await self.send_ws_data(
                        ws,
                        500,
                        f"[ERROR] Experiment Error: {e}",
                        experiment,
                        data_type="text",
                        generating=False,
                        command_options=['redo', 'resume', 'stop']
                    )

                dt1 = time.time() - t1
                # Successfully run current protocol
                logger.info(f"RunExperimentProtocol: {experiment.uuid}-{_i}-{_j}, status: {status} in {dt1} seconds")
                await self.send_ws_data(
                    ws,
                    200,
                    f"[INFO] Run Protocol {_j + 1} spend time: {dt1}",
                    experiment,
                    data_type="text",
                    generating=False,
                    command_options=['start']
                )

            logger.info(f"RunExperimentProtocol: [INFO] Protocol {_i + 1} executed successfully")
            await self.send_ws_data(
                ws,
                200,
                f"[INFO] Protocol {_i + 1} executed successfully",
                experiment,
                data_type="text",
                generating=False,
                command_options=['start']
            )

        logger.info("RunExperiment: [INFO] Experiment executed successfully")
        await self.send_ws_data(
            ws,
            200,
            "[INFO] Experiment executed successfully",
            experiment,
            data_type="text",
            generating=False,
            state='stop',
        )

    @timer
    async def run_protocol(
        self,
        ws: WebSocket,
        experiment: Experiment,
        protocol: str,
        retry_times: int = 3
    ):
        """Run Protocol"""

        protocol_resp = experiment.sdk.create_protocol_from_str(
            json_string=protocol,
            debug=True,
        )
        # logger.debug(
        #     f"[run_protocol]: protocol_resp: {protocol_resp}"
        # )
        protocol_id = protocol_resp['data']['id']
        await self.send_ws_data(
            ws,
            200,
            f"[STEP] Create Protocol: {protocol_id}",
            experiment,
            data_type="text",
            generating=True,
        )

        run_resp = experiment.sdk.create_run(
            protocol_id=protocol_id,
        )
        logger.debug(
            f"[run_protocol]: run_resp: {run_resp}"
        )
        run_id = run_resp['data']['id']
        await self.send_ws_data(
            ws,
            200,
            f"[STEP] Create Run: {run_id}",
            experiment,
            data_type="text",
            generating=True,
        )

        status = await self.start_run(
            ws=ws,
            experiment=experiment,
            run_id=run_id,
            retry_times=retry_times,
            protocol=protocol,
        )
        return status

    @timer
    async def start_run(
        self,
        ws: WebSocket,
        experiment: Experiment,
        run_id: str,
        retry_times: int,
        protocol: str,
    ):
        """Run commands"""
        protocol_info = json.loads(protocol)
        # Initial status
        run_info = self.get_current_run_status(
            experiment, run_id
        )
        status = run_info['status']
        # run commands until stop or exception status
        while status not in MachineStatus.STABLE_STATUS + MachineStatus.EXCEPTION_STATUS:
            # run next step
            experiment.sdk.run_action(
                run_id=run_id,
                action_type=ActionType.play,
            )

            run_info = self.get_current_run_status(
                experiment, run_id
            )
            status = run_info['status']
            current_command_index = run_info['currentCommandIndex']
            logger.info(f"[start_run] current_step: {current_command_index}")
            logger.info(f"[start_run] current_status: {status}")
            await self.send_ws_data(
                ws,
                200,
                f"[INFO] current RUN[{run_id}] step: {current_command_index}, status: {status}",
                experiment,
                data_type="text",
                generating=True,
            )
            status = self.wait_until_done(experiment, run_id)
            logger.info(f"[start_run] current_status: {status}")

            if status in MachineStatus.PAUSED_STATUS:
                captured = False
                labware_id = None
                if current_command_index < 1:
                    continue
                command_info = protocol_info['commands'][current_command_index]
                if command_info.get('params'):
                    params = command_info['params'] or {}
                    is_mix_end = params.get('isMixEnd')
                    last_3_step_command_info = protocol_info['commands'][current_command_index - 3]
                    labware_id = last_3_step_command_info['params'].get('labwareId')
                    if is_mix_end and labware_id:
                        experiment.sdk.capture_labware(run_id, labware_id)
                        captured = True

                check_result = await self.check_machine_status(ws, experiment, protocol_info, current_command_index)

                if captured:
                    experiment.sdk.release_labware(run_id, labware_id)

                check_result_data = check_result.get('data') or {}
                if check_result_data.get('anomaly'):
                    image_data = check_result_data.pop('encoded_image', None)
                    if image_data:
                        image_file_name = uuid.uuid4().hex + '.jpg'
                        with open(os.path.join(IMAGE_PATH, image_file_name), 'wb') as f:
                            f.write(base64.b64decode(image_data))
                        await self.send_ws_data(
                            ws,
                            200,
                            image_file_name,
                            experiment,
                            data_type="image",
                            generating=True,
                        )
                    if not check_result_data.get('redo'):
                        raise ExperimentException(f"check_machine_status failed: {status}")
                    # error status
                    handle_result = False
                    for _i in range(retry_times):
                        logger.debug(
                            f"[start_run] handle_machine_status for the {_i + 1} time: {check_result}"
                        )
                        handle_result = self.handle_machine_status(
                            experiment,
                            run_id,
                            protocol_info,
                            current_command_index,
                        )
                        # TODO: handle error
                        await self.send_ws_data(
                            ws,
                            200,
                            f"[STEP] handle Run[{run_id}] failed: {handle_result}",
                            experiment,
                            data_type="text",
                            generating=True,
                        )
                        if handle_result:
                            break
                    # handle failed
                    if not handle_result:
                        raise ExperimentException(
                            f"Experiment failed with exception: {check_result}, and handle_result is {handle_result}"
                        )

        if status in MachineStatus.STABLE_STATUS:
            # status == 'succeeded' | 'stopped'
            logger.debug(f"[start_run] current run into stable status: {run_id}: {status}")
            await self.send_ws_data(
                ws,
                200,
                f"[INFO] current run success: {run_id}",
                experiment,
                data_type="text",
                generating=False,
            )

        if status in MachineStatus.EXCEPTION_STATUS:
            raise ExperimentException(
                f"[start_run] experiment failed with status: {status}")

        return status

    @timer
    async def redo_action(
        self,
        ws_conn: WebSocket,
        experiment: Experiment,
    ):
        """Redo current action"""
        current_run_id = experiment.get_current_run()
        resp = experiment.sdk.run_redo(current_run_id)
        logger.debug(f"[redo_action]Redo current action: {current_run_id}, {resp}")
        await self.send_ws_data(
            ws_conn,
            200,
            f"[INFO] Redo current action: {current_run_id}",
            experiment,
            data_type="text",
            generating=True,
        )
        status = self.wait_until_done(experiment, current_run_id)
        await self.send_ws_data(
            ws_conn,
            200,
            f"[INFO] Redo current action: {current_run_id} result: {status}",
            experiment,
            data_type="text",
            generating=False,
            command_options=['redo', 'resume']
        )
        return status

    @timer
    async def resume_run(
        self,
        ws: WebSocket,
        experiment: Experiment,
        retry_times: int = 3,
    ):
        """Resume run"""
        current_run_id = experiment.get_current_run()
        await self.send_ws_data(
            ws,
            200,
            f"[INFO] Resume run: {current_run_id}",
            experiment,
            data_type="text",
            generating=True,
        )
        status = await self.start_run(
            ws=ws,
            experiment=experiment,
            run_id=current_run_id,
            retry_times=retry_times,
            protocol=experiment.protocols[experiment.current_protocol_index][0],
        )
        if status == MachineStatus.STABLE_STATUS[1]:
            # status == 'succeeded'
            logger.debug(f"[resume_run]Current run into stable status: {current_run_id}")
            await self.send_ws_data(
                ws,
                200,
                f"[INFO] Current run success: {current_run_id}: {status}",
                experiment,
                data_type="text",
                generating=False,
                command_options=['resume', 'stop']
            )
            # current run execute successfully, ready to run next protocol
            experiment.current_protocol_index += 1
            experiment.status = status
            await self.start_experiment(
                ws=ws,
                experiment=experiment,
            )
        else:
            logger.debug(f"[resume_run]Current run failed: {current_run_id}: {status}")
            await self.send_ws_data(
                ws,
                200,
                f"[INFO] Current run failed: {current_run_id}: {status}",
                experiment,
                data_type="text",
                generating=False,
                command_options=['retry', 'stop']
            )

    async def check_machine_status(
            self,
            ws: WebSocket,
            experiment: Experiment,
            protocol_info: dict,
            command_index: int,
            sleep_time: int = 3
    ):
        """Check machine with camera, return machine status."""
        if command_index == 0:
            # initial status
            status = experiment.vlm_sdk.start_detection('A0', 'top')
            logger.info(f"[check_machine_status] initial status: {status}")
            time.sleep(sleep_time)
            status = experiment.vlm_sdk.end_detection('A0', 'top')
            return status
        command_info = protocol_info['commands'][command_index]
        logger.info(f"[check_machine_status] command_info: {command_info}")
        if not (command_info.get('commandType') and command_info.get('params')):
            # miss command information
            return {"status": "success", "message": "miss command information", "code": 200}

        if command_info['commandType'] == 'pickUpTip':
            wellname = command_info['params']['wellName']
            camera_type = 'side'
        elif command_info['commandType'] in ('aspirate', 'dispense') and 'isMixEnd' not in command_info['params']:
            wellname = command_info['params']['wellName']
            camera_type = 'side'
        elif command_info['params'].get('isMixEnd'):
            camera_type = 'bottom'
            wellname = protocol_info['commands'][command_index - 3]['params']['wellName']
            x_position = 0
            if wellname in ("A1", "A2", "A3", "A4"):
                x_position = 20
            elif wellname in ("A9", "A10", "A11", "A12"):
                x_position = -20
            if x_position:
                experiment.sdk.move_dx(8, x_position)
        else:
            return {"status": "success", "message": "no need to check", "code": 200}
        try:
            await self.send_ws_data(
                ws,
                200,
                f"[STEP] Start {camera_type} camera detection...",
                experiment,
                data_type="text",
                generating=True,
            )
            status = experiment.vlm_sdk.start_detection(wellname, camera_type)
            # logger.info(f"[check_machine_status] start_detection status: {status}")
            time.sleep(sleep_time)
            status = experiment.vlm_sdk.end_detection(wellname, camera_type)
            logger.info(
                f"[check_machine_status] end_detection status: "
                f"anomaly: {status['data'].get('anomaly')}, redo: {status['data'].get('redo')}"
            )
        except Exception as e:
            status = {"status": "error", "message": str(e), "code": 500}
            await self.send_ws_data(
                ws,
                500,
                f"[ERROR] check_machine_status failed: {status}",
                experiment,
                data_type="text",
                generating=True,
                command_options=['stop']
            )
            raise ExperimentException(f"check_machine_status failed: {status}")
        if status.get('code') != 200:
            await self.send_ws_data(
                ws,
                500,
                f"[ERROR] check_machine_status failed: {status}",
                experiment,
                data_type="text",
                generating=True,
                command_options=['stop']
            )
            raise ExperimentException(f"check_machine_status failed: {status}")
        return status

    @timer
    def handle_machine_status(
        self,
        experiment: Experiment,
        run_id: str,
        protocol_info: dict,
        current_command_index: int,
    ):
        """Handle machine according to the status"""
        # get commands from protocol and current command index
        commands = protocol_info['commands']
        redo_commands = experiment.vlm_sdk.get_redo_commands(
            current_command_index,
            commands
        )
        experiment.sdk.run_commands(
            run_id=run_id,
            commands=redo_commands
        )
        return True
