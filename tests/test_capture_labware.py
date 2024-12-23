

import logging
from functools import wraps
from urllib.parse import urljoin
from typing import Optional, Callable, Dict

import requests
import requests.status_codes

from enum import Enum


class ActionType(Enum):
    play = 'play'
    pause = 'pause'
    stop = 'stop'


logger = logging.getLogger(__name__)

TIMEOUT = 3


class AlphaToolSdkException(Exception):
    pass


def parse_response(func) -> Callable[..., Dict]:
    """response处理"""
    @wraps(func)
    def wrapper(*args, **kwargs):
        response = exception = None
        for i in range(6):
            try:
                response: requests.Response = func(*args, **kwargs)
            except requests.Timeout as e:
                exception = e
                continue
            else:
                break
        if response is None:
            raise exception
        # print("[DEBUG]: request.headers: {}".format(response.request.headers))
        if response.status_code not in range(200, 300):
            logger.debug(
                f"AlphaTool request Exception: \n"
                f"request: {response.request.__dict__} \n"
                f"response: {response.__dict__}"
            )
            raise AlphaToolSdkException(
                f"AlphaTool response status code error: \n"
                f"response: [{response.status_code}] {response.content}"
            )
        try:
            alphatool_response = response.json()
        except Exception:
            raise AlphaToolSdkException(
                f"AlphaTool response json serialize failed: {response.content}"
            )
        if not alphatool_response.get('success'):
            raise AlphaToolSdkException(
                f"AlphaTool api get an error: {alphatool_response}"
            )
        else:
            return alphatool_response

    return wrapper


class AlphaTool(object):

    def __init__(self, base_url: str, timeout: int = TIMEOUT) -> None:
        self.request_session = requests.Session()
        self.base_url = base_url
        self.timeout = timeout

    @parse_response
    def create_protocol(
        self,
        files,
        debug=True,
    ) -> requests.Response:
        """创建协议"""
        path = '/protocols'
        debug = 'true' if debug else 'false'
        req_body = {
            'debug': debug,
        }
        return self.request_session.post(
            url=urljoin(self.base_url, path),
            files=files,
            data=req_body,
        )

    @parse_response
    def create_protocol_from_str(
        self,
        json_string: str,
        debug=True,
    ) -> requests.Response:
        """根据protocol的json字符串创建protocol"""
        from io import StringIO
        s_io = StringIO(json_string)
        path = '/protocols'
        debug = 'true' if debug else 'false'
        req_body = {
            'debug': debug,
        }
        return self.request_session.post(
            url=urljoin(self.base_url, path),
            files={
                'files': ('pre_check.json', s_io),
            },
            data=req_body,
        )

    @parse_response
    def create_run(
        self,
        protocol_id: str,
        server_project_id: Optional[str] = None,
        server_protocol_id: Optional[str] = None,
        server_url: Optional[str] = None,
        server_token: Optional[str] = None,
        server_device_id: Optional[str] = None,
    ) -> requests.Response:
        """创建执行任务
        reference: https://apifox.com/apidoc/shared-0dd65fe0-ecd3-4427-a19c-323b9503e1ac/api-192817161
        """
        path = '/runs'
        req_body = {
            'protocolId': protocol_id,
        }
        if server_project_id:
            req_body['serverProjectId'] = server_project_id
        if server_protocol_id:
            req_body['serverProtocolId'] = server_protocol_id
        if server_url:
            req_body['serverUrl'] = server_url
        if server_token:
            req_body['serverToken'] = server_token
        if server_device_id:
            req_body['serverDeviceId'] = server_device_id
        return self.request_session.post(
            urljoin(self.base_url, path),
            json={
                'data': req_body
            }
        )

    @parse_response
    def get_run(
        self,
        run_id: str,
    ) -> requests.Response:
        """获取当前任务信息: 状态,步骤等
        reference: https://apifox.com/apidoc/shared-0dd65fe0-ecd3-4427-a19c-323b9503e1ac/api-192817163
        """
        path = f'/runs/{run_id}'
        return self.request_session.get(
            url=urljoin(self.base_url, path),
            timeout=self.timeout
        )

    @parse_response
    def get_current_run(self):
        """获取当前run"""
        path = '/runs/current'
        return self.request_session.get(
            url=urljoin(self.base_url, path),
            timeout=TIMEOUT
        )

    @parse_response
    def run_action(
        self,
        run_id: str,
        action_type: ActionType,
    ) -> requests.Response:
        """控制任务
        reference: https://apifox.com/apidoc/shared-0dd65fe0-ecd3-4427-a19c-323b9503e1ac/api-192817164
        """
        path = f'/runs/{run_id}/actions'
        req_body = {
            'data': {
                'actionType': action_type.value,
            }
        }
        return self.request_session.post(
            url=urljoin(self.base_url, path),
            json=req_body,
        )

    @parse_response
    def run_redo(
        self,
        run_id: str,
        count: int = 1,
    ) -> requests.Response:
        """重做上一步
        reference: https://apifox.com/apidoc/shared-0dd65fe0-ecd3-4427-a19c-323b9503e1ac/api-222332955
        """
        path = f"/runs/{run_id}/redo"
        return self.request_session.post(
            url=urljoin(self.base_url, path),
            json={
                'count': count
            }
        )

    @parse_response
    def move_position(self, channel: str, x: float, y: float, z: float):
        """
        将枪头移动到某个位置
        reference: https://apifox.com/apidoc/shared-0dd65fe0-ecd3-4427-a19c-323b9503e1ac/api-192817154
        """
        path = f"/pipette/{channel}/move-xyz/{x}/{y}/{z}"
        return self.request_session.post(
            url=urljoin(self.base_url, path)
        )

    @parse_response
    def capture_labware(
        self,
        run_id: str,
        labware_id: str,
        to_location: tuple[int, int, int] = (50, 322, 40)
    ):
        """
        使用抓手抓取Labware到某处
        reference: https://apifox.com/apidoc/shared-0dd65fe0-ecd3-4427-a19c-323b9503e1ac/api-237932740
        """
        path = f"/runs/{run_id}/captureLabwareTo"
        return self.request_session.post(
            url=urljoin(self.base_url, path),
            headers={'ig-run': 'true'},
            json={
                'labwareId': labware_id,
                'toLocation': {
                    "x": to_location[0],
                    "y": to_location[1],
                    "z": to_location[2]
                }
            }
        )

    @parse_response
    def release_labware(self, run_id: str, labware_id: str):
        """
        将labware放回原处
        reference: https://apifox.com/apidoc/shared-0dd65fe0-ecd3-4427-a19c-323b9503e1ac/api-237934499
        """
        path = f"/runs/{run_id}/releaseLabware"
        return self.request_session.post(
            url=urljoin(self.base_url, path),
            headers={'ig-run': 'true'},
            json={
                'labwareId': labware_id,
            }
        )


def main():

    import json
    import time
    # 初始化api
    sdk = AlphaTool('http://172.28.102.162:41950')

    # 创建协议
    with open('ATOPlexHIV_磁化测试.json', 'r') as f:
        resp = sdk.create_protocol(
            {'files': f},
            # 执行完都暂停
            debug=True
        )
        print(f"创建Protocol: {resp['success']}", flush=True)
        protocol_id = resp['data']['id']

    with open('ATOPlexHIV_磁化测试.json', 'r') as f:
        protocol_data = json.loads(f.read())
        commands = protocol_data['commands']

    # 创建执行任务
    resp = sdk.create_run(
        protocol_id=protocol_id
    )
    print(f"创建Run: {resp['success']}", flush=True)
    run_id = resp['data']['id']
    print(f"Run ID: {run_id}", flush=True)

    # 执行任务动作
    status = 'idle'

    while status not in ('stop', 'succeeded'):
        resp = sdk.run_action(
            run_id,
            ActionType.play
        )
        print(f"执行动作: {resp['success']}", flush=True)

        current_data = sdk.get_run(run_id)['data']
        status = current_data['status']
        current_command_index = current_data['currentCommandIndex']
        current_command_text = current_data['currentCommandText']
        print(f"当前状态: {status}, 当前动作: {current_command_text}", flush=True)
        while status == 'running':
            print('.', end='', flush=True)
            status = sdk.get_run(run_id)['data']['status']
            time.sleep(1)

        if status == 'paused':
            print(f"当前状态: {status}, 暂停中", flush=True)
            command_info = commands[current_command_index]
            is_mix_end = command_info.get('params', {}).get('isMixEnd')
            if is_mix_end:
                print(f"is_mix_end: {is_mix_end}, 开始使用抓手抓取Labware到 {command_info['params']['labwareId']}", flush=True)
                sdk.capture_labware(run_id, command_info['params']['labwareId'])
                print("抓取Labware完成", flush=True)
                user_input = 'n'
                while user_input != 'y':
                    user_input = input("输入y将抓手放回 (y/n)")
                sdk.release_labware(run_id, command_info['params']['labwareId'])
                print("抓手放回完成", flush=True)

        if status in ('stop', 'succeeded'):
            print(f"当前状态: {status}, 实验结束", flush=True)
            break


def test_capture_labware():
    import json
    import time
    # 初始化api
    sdk = AlphaTool('http://172.28.102.162:41950')

    sdk.capture_labware('72069ff3-7f09-4973-8244-0dc3bbd5d5e5', 'f79fb0a6-9083-45f6-a027-741ca3813fec:mgi/biorad_96_wellplate_200ul_pcr/1')


if __name__ == '__main__':
    main()
    # test_capture_labware()
