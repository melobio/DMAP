
import json
import time
import logging
import requests

from uuid import uuid4
from dataclasses import dataclass, field, asdict
from typing import Dict, Any, List
from redis import Redis
from fastapi import WebSocket

from config import config
from static import REDIS_KEYS_PREFIX, ActionType
from utils import Singleton, timer, get_current_datetime_str
from logic.alphatool_sdk import AlphaTool, AlphaToolSdkException


logger = logging.getLogger(__name__)


# 重试次数
RETRY_TIMES = 3
# polling run status interval, seconds 间隔多久检查当前运行状态
CHECK_INTERVAL = 1
# Exception machine status
EXCEPTION_STATUS = (
    'failed',
    'blocked-by-open-door'
)
# 异常类型和对应处理方式的映射
ISSUE_TYPE_ACTION_MAPPING = {
    'type1': 'redo',
    'type2': 'stop',
}
# redis key 前缀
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
    """实验"""

    # 会话id
    conversation_uuid: str
    uuid: str = field(default_factory=lambda: uuid4().hex)
    name: str = 'New Experiment'
    experiment_type: str = 'alphatool'
    create_time: str = field(default_factory=get_current_datetime_str)
    update_time: str = field(default_factory=get_current_datetime_str)
    # alphatool 机器连接信息, 默认从配置文件取
    alphatool_baseurl: str = config['ALPHATOOL_BASEURL']
    # jetson 摄像头服务url地址
    jetson_baseurl: str = config['JETSON_BASEURL']

    # 实验的protocols
    protocols: List[List[str]] = field(default_factory=list)
    # 板位信息列表
    panel_list: List[List[int]] = field(default_factory=list)
    # 运行过程列表
    runs: List[Dict] = field(default_factory=list)

    # 当前protocol
    current_protocol_index: int = 0
    # 当前运行任务信息
    current_run: Dict = field(default_factory=dict)
    status: str = 'idle'

    @property
    def sdk(self) -> AlphaTool:
        return AlphaTool(self.alphatool_baseurl)

    def asdict(self) -> Dict[str, Any]:
        """asdict 将dataclass对象转换为字典"""
        return asdict(self)

    def get_current_run(self) -> str:
        """获取当前运行程序"""
        resp = self.sdk.get_current_run()
        current_run_id = resp['data']['current']['id']
        return current_run_id


class ExperimentManager(metaclass=Singleton):
    """
    运行实验
    1. 检查机器状态: 如果是有正在运行的run, 则停止当前run
    - 执行前置检查任务 **检查的protocol数量和实验的protocol数量一致, 都通过current_protocol_index指定
    2. 循环执行protocols的实验步骤
        1. 创建Protocol, 并保存protocol的信息, protocol_id -- protocol_info
        2. 创建Run, 并保存run信息 run_id -- run_info
            1. While True: 运行Run的action -- current_action_index
            2. 轮询检查机器状态:
                当前action的index: currentCommandIndex,
                当前run状态: status:
                    idle    创建完成，未执行
                    running 执行中
                    pause-requested 请求暂停中（还没暂停）
                    paused  暂停中
                    stop-requested  请求停止中（还没停止）
                    stopped 已停止
                    failed  失败
                    finishing   正在结束
                    succeeded   成功
                    blocked-by-open-door    暂停（因门被打开）
            3. 检查到action是paused状态后, 发送当前状态信息到检测服务
            4. 根据返回对比异常状态与处理方法对照表进行处理
            5. 处理retry_times之后仍失败则退出并报错, 否则进入下一个action
    """

    def __init__(self, redis_conn: Redis) -> None:
        self.redis_conn = redis_conn
        self.ws_connections: Dict[str, WebSocket] = {}
        self.conversations = {}
        self.load_experiments()

    def load_experiments(self):
        """读取redis所有的实验数据"""
        experiment_uuids = self.redis_conn.keys(
            EXPERIMENT_KEY_PREFIX + '*'
        )  # type: Any
        for e_uuid in experiment_uuids:
            experiment_info = self.redis_conn.get(e_uuid)  # type: Any
            experiment = Experiment(**json.loads(experiment_info))
            self.conversations[experiment.conversation_uuid] = experiment

    def save_experiment(self, experiment: Experiment):
        """保存experiment到redis"""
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
        """读取redis实验数据->experiment对象"""
        experiment_info = self.redis_conn.get(
            EXPERIMENT_KEY_PREFIX + experiment_uuid
        )  # type: Any
        experiment = Experiment(**json.loads(experiment_info))
        return experiment

    def get_experiment_by_conversation(self, conversation_uuid: str):
        """根据对话获取实验对象"""
        experiment = self.conversations.get(conversation_uuid)
        if not experiment:
            experiment = Experiment(conversation_uuid=conversation_uuid)
            self.save_experiment(experiment)
            self.conversations[conversation_uuid] = experiment
        return experiment

    def get_current_run_status(self, experiment: Experiment, run_id: str):
        """获取当前run状态并保存"""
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
        """等待动作执行完成"""
        if not run_id:
            run_id = experiment.get_current_run()
        status = self.get_current_run_status(experiment, run_id)['status']
        logger.info(f"[wait_until_done] current_status: {status}")
        while status in MachineStatus.DOING_STATUS:
            # 正在运行
            logger.debug(f"[wait_until_done] sleep for {CHECK_INTERVAL}")
            time.sleep(check_interval)

            status = self.get_current_run_status(
                experiment, run_id
            )['status']
        logger.debug(f"[wait_until_done] current_status: {status}")
        return status

    def try_stop_current_run(self, experiment: Experiment):
        """尝试停止当前任务"""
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
        """向websocket发送数据: text or image data"""
        experiment_info = experiment.asdict()
        # protocols数据太大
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
                    # 实验是否还在进行, True表示进行中不需要等待用户指令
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
        """从实验记录的protocol_index开始实验"""
        # 可能有正在运行的实验, 尝试停止
        logger.info(f"try_stop_current_run: {experiment.uuid}")
        self.try_stop_current_run(experiment)

        # 从protocol_index开始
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
                logger.info(f"实验当前执行到: {start_protocol_index}, 跳过当前第{_i}个protocol")
                continue
            logger.info(f"StartExperiment: {experiment.uuid}: {_i} protocol")
            experiment.current_protocol_index = _i
            self.save_experiment(experiment)
            for _j, protocol in enumerate(protocols):
                # TODO: 机器回到原点
                self.wait_until_done(experiment)
                # 机器返回状态是stopped, 执行仍会提示在running 所以等待1秒
                # time.sleep(1)
                experiment.sdk.move_position('8', 0, 0, 0)

                # TODO: 板位布局识别
                await self.send_ws_data(
                    ws,
                    200,
                    "[STEP] 开始板位布局识别 Board Recognition",
                    experiment,
                    data_type="text",
                    generating=True,
                )
                result = self.check_machine_status('BOARD_RECOGNITION')
                if result.get('error'):
                    raise ExperimentException(

                    )

                # TODO: 移液器检查
                await self.send_ws_data(
                    ws,
                    200,
                    "[STEP] 开始移液器检查 Liquid Movement",
                    experiment,
                    data_type="text",
                    generating=True,
                )
                result = self.check_machine_status('LIQUID_MOVEMENT')
                if result.get('error'):
                    raise ExperimentException(
                        f"移液器检查检查失败: {result.get('message')}"
                    )

                # 运行protocol
                t1 = time.time()
                try:
                    # 遇到错误暂停
                    status = await self.run_protocol(
                        ws=ws,
                        experiment=experiment,
                        protocol=protocol,
                        retry_times=retry_times,
                    )
                except ExperimentException as e:
                    await self.send_ws_data(
                        ws,
                        500,
                        f"[ERROR] 实验遇到问题: {e}",
                        experiment,
                        data_type="text",
                        generating=False,
                        command_options=['retry', 'resume', 'stop']
                    )

                dt1 = time.time() - t1

                # 当前protocol执行完成
                logger.info(f"RunExperimentProtocol: {experiment.uuid}-{_i}-{_j} in {dt1} seconds")
                await self.send_ws_data(
                    ws,
                    200,
                    f"[INFO] 运行Protocol {_j + 1}花费时间: {dt1}",
                    experiment,
                    data_type="text",
                    generating=False,
                    command_options=['start']
                )

            logger.info(f"RunExperimentProtocol: [INFO] Protocol {_i + 1}执行完成")
            await self.send_ws_data(
                ws,
                200,
                f"[INFO] Protocol {_i + 1}执行完成",
                experiment,
                data_type="text",
                generating=False,
                command_options=['start']
            )

        logger.info("RunExperiment: 实验执行完成")
        await self.send_ws_data(
            ws,
            200,
            "[INFO] 实验已结束",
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
        """运行Protocol"""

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
            f"[STEP] 创建Protocol: {protocol_id}",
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
            f"[STEP] 创建Run: {run_id}",
            experiment,
            data_type="text",
            generating=True,
        )

        status = await self.start_run(
            ws=ws,
            experiment=experiment,
            run_id=run_id,
            retry_times=retry_times,
        )
        return status

    @timer
    async def start_run(
        self,
        ws: WebSocket,
        experiment: Experiment,
        run_id: str,
        retry_times: int,
    ):
        """运行实验步骤"""
        # 初始化状态
        run_info = self.get_current_run_status(
            experiment, run_id
        )
        status = run_info['status']
        # 循环状态至 停止/意外状态
        while status not in MachineStatus.STABLE_STATUS + MachineStatus.EXCEPTION_STATUS:
            # 运行下一步
            experiment.sdk.run_action(
                run_id=run_id,
                action_type=ActionType.play,
            )

            run_info = self.get_current_run_status(
                experiment, run_id
            )
            status = run_info['status']

            logger.info(f"[start_run] current_step: {run_info['currentCommandIndex']}")
            logger.info(f"[start_run] current_status: {status}")
            await self.send_ws_data(
                ws,
                200,
                f"[INFO] 运行RUN[{run_id}]步骤: {run_info['currentCommandIndex']}, 状态: {status}",
                experiment,
                data_type="text",
                generating=True,
            )
            status = self.wait_until_done(experiment, run_id)
            logger.info(f"[start_run] current_status: {status}")

            if status in MachineStatus.PAUSED_STATUS:
                # action.end
                # TODO: 每次到暂停状态, 等待指令
                # return status
                # TODO: 暂停状态: 上传当前机器状态和动作类型 & 处理机器异常
                check_result = self.check_machine_status(run_info)
                # TODO: 判断当前步骤的params.isMixEnd 是否为true # 判断是当前步骤还是上一步骤
                # 1. 抓取params.labwareId
                # 2. 拍照 - 等它拍照完
                # 3. 放回params.labwareId
                logger.debug(
                    f"[start_run] check_machine_status: {check_result}"
                )
                await self.send_ws_data(
                    ws,
                    200,
                    f"[STEP] JETSON检查RUN[{run_id}]状态: {check_result}",
                    experiment,
                    data_type="text",  # TODO: maybe image
                    generating=True,
                )
                # TODO: 判断需要做操作的状态
                if check_result.get('status') == 'error':
                    # 异常状态
                    handle_result = False
                    for _i in range(retry_times):
                        logger.debug(
                            f"[start_run] check_machine_status for the {_i + 1} time: {check_result}"
                        )                        
                        handle_result = self.handle_machine_status(check_result)
                        # TODO: 处理异常
                        await self.send_ws_data(
                            ws,
                            200,
                            f"[STEP] 处理Run[{run_id}]异常的结果: {handle_result}",
                            experiment,
                            data_type="text",
                            generating=True,
                        )
                        if handle_result:
                            break
                    # 处理失败了
                    if not handle_result:
                        raise ExperimentException(
                            f"Experiment failed with exception: {check_result}, and handle_result is {handle_result}"
                        )
            # action.start
            check_result = self.check_machine_status(run_info)
            # status = self.wait_until_done(experiment, run_id)

            # await self.send_ws_data(
            #     ws,
            #     200,
            #     f"[STEP] JETSON检查RUN[{run_id}]状态: {check_result}",
            #     experiment,
            #     data_type="text",
            #     generating=True,
            # )

        if status in MachineStatus.STABLE_STATUS:
            # status == 'succeeded' | 'stopped'
            logger.debug(f"[start_run]当前任务到达终止状态: {run_id}: {status}")
            await self.send_ws_data(
                ws,
                200,
                f"[INFO] 当前任务执行成功: {run_id}",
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
        """重做当前操作"""
        current_run_id = experiment.current_run['id']
        resp = experiment.sdk.run_redo(current_run_id)
        logger.debug(f"[redo_action]重做当前操作: {current_run_id}, {resp}")
        await self.send_ws_data(
            ws_conn,
            200,
            f"[INFO] 重做当前操作: {current_run_id}",
            experiment,
            data_type="text",
            generating=True,
        )
        status = self.wait_until_done(experiment, current_run_id)
        await self.send_ws_data(
            ws_conn,
            200,
            f"[INFO] 重做当前操作: {current_run_id} result: {status}",
            experiment,
            data_type="text",
            generating=False,
        )
        return status

    @timer
    async def resume_run(
        self,
        ws: WebSocket,
        experiment: Experiment,
        retry_times: int = 3,
    ):
        """继续实验"""
        current_run_id = experiment.current_run['id']
        await self.send_ws_data(
            ws,
            200,
            f"[INFO] 恢复运行任务: {current_run_id}",
            experiment,
            data_type="text",
            generating=True,
        )
        status = await self.start_run(
            ws=ws,
            experiment=experiment,
            run_id=current_run_id,
            retry_times=retry_times
        )
        if status == MachineStatus.STABLE_STATUS[1]:
            # status == 'succeeded'
            logger.debug(f"[resume_run]当前任务执行成功: {current_run_id}")
            await self.send_ws_data(
                ws,
                200,
                f"[INFO] 当前任务执行成功: {current_run_id}: {status}",
                experiment,
                data_type="text",
                generating=False,
                command_options=['start', 'stop']
            )
            # 当前run执行成功后, 准备执行下一个protocol
            experiment.current_protocol_index += 1
            experiment.status = status
            await self.start_experiment(
                ws=ws,
                experiment=experiment,
            )
        else:
            logger.debug(f"[resume_run]当前任务状态: {current_run_id}: {status}")
            await self.send_ws_data(
                ws,
                200,
                f"[INFO] 当前任务执行没有成功: {current_run_id}: {status}",
                experiment,
                data_type="text",
                generating=False,
                command_options=['retry', 'stop']
            )

    @timer
    def check_machine_status(self, type):
        """调用视频检测服务,返回当前异常状态"""
        # TODO: 调用接口
        
        return {}

    @timer
    def handle_machine_status(self, machine_status):
        """根据相机返回的状态做相应动作"""
        # TODO: 相应逻辑
        # 成功处理
        return True
