
import time
import sys
import src

sys.path.append(
    src.__path__[0]
)

from src.logic.alphatool_sdk import ActionType
from src.logic.alphatool_sdk import AlphaTool


protocol_file = 'test_protocol.json'

sdk = AlphaTool(
    # 'http://172.28.98.209:41950'
    'http://172.28.102.162:41950'
)


PROTOCOL_ID = None
# PROTOCOL_ID = '7de8e7fa-3b21-4b6f-a88f-c97ba7728ef6'
RUN_ID = None
# RUN_ID = 'ceea4297-4bfc-47f8-9875-f744a237ae1e'


class TestSdk:

    def test_create_protocol(self):
        """
        """
        with open(protocol_file, 'r') as f:
            resp = sdk.create_protocol(
                {'files': f},
                debug=True
            )

        assert resp.get('success')
        assert resp['data']['id']

        global PROTOCOL_ID
        PROTOCOL_ID = resp['data']['id']

    # def test_get_current_run(self):
    #     """
    #     {
    #     'code': 200,
    #     'message': 'Success',
    #     'success': True,
    #     'data': {
    #         'current':{
    #             'id': '36319772-c1af-467d-a041-ee0f97eae853',
    #             'status': 'paused',
    #             'protocolId': '7de8e7fa-3b21-4b6f-a88f-c97ba7728ef6',
    #             'current': True,
    #             'actions': [],
    #             'errors': [],
    #             'pipettes': [],
    #             'labware': [],
    #             'labwareOffsets': None,
    #             'currentCommandIndex': 6,
    #             'startDate': '2024-10-21T09:01:25.127Z',
    #             'finishDate': None,
    #             'serverProjectId': None,
    #             'serverProtocolId': None,
    #             'serverUrl': None,
    #             'serverToken': None,
    #             'serverDeviceId': None,
    #             'synced': False,
    #             'debug': True,
    #             'createDate': '2024-10-21T09:00:50.000Z',
    #             'updateDate': '2024-10-21T09:05:06.000Z',
    #             'deleteDate': None
    #         },
    #     'isBusy': True
    #     }}
    #     """
    #     resp = sdk.get_current_run()

    #     print(resp)
    #     assert resp.get('success')
    #     global RUN_ID
    #     RUN_ID = resp['data']['current']['id']

    # def test_get_run(self):
    #     """
    #     {'code': 200, 'message': 'Success', 'success': True, 'data': {'id': 'e767cac7-157c-4bda-af19-f85b8535bc55', 'status': 'idle', 'protocolId': 'f090530e-44b0-4b0c-99ae-7f634cc10fb1', 'current': True, 'actions': [], 'errors': [], 'pipettes': [], 'labware': [], 'labwareOffsets': None, 'currentCommandIndex': -1, 'startDate': None, 'finishDate': None, 'serverProjectId': None, 'serverProtocolId': None, 'serverUrl': None, 'serverToken': None, 'serverDeviceId': None, 'synced': False, 'debug': False, 'createDate': '2024-10-21T08:00:44.000Z', 'updateDate': '2024-10-21T08:00:44.000Z', 'deleteDate': None}}
    #     """
    #     resp = sdk.get_run(
    #         RUN_ID
    #     )
    #     assert resp.get('success')
    #     assert resp['data']['id']
    #     RUN_ID = resp['data']['id']
    #     print(resp)

    # # def test_run_action(self):
    # #     """
    # #     {'code': 200, 'message': 'Success', 'success': True, 'data': True}
    # #     """
    # #     resp = sdk.run_action(
    # #         RUN_ID,
    # #         ActionType.stop
    # #     )
    # #     assert resp.get('success')
    # #     assert resp['data']

    # # def test_run_redo(self):
    # #     resp = sdk.run_redo(
    # #         RUN_ID
    # #     )
    # #     assert resp.get('success')
    # #     assert resp['data']

    # def test_stop_current_run(self):
    #     resp = sdk.get_current_run()

    #     print(resp)
    #     assert resp.get('success')
    #     current_run = resp['data']['current']

    #     if current_run['id'] and current_run['status'] not in (
    #         'succeeded', 'stopped', 'failed'
    #     ):
    #         print(sdk.run_action(current_run['id'], ActionType.stop))

    # def test_create_protocol_from_json(self):
    #     from src.logic.alphatool_checks import tips_test
    #     resp = sdk.create_protocol_from_str(
    #         tips_test(3),
    #         debug=True
    #     )
    #     assert resp.get('success')
    #     assert resp['data']['id']

    #     global PROTOCOL_ID
    #     PROTOCOL_ID = resp['data']['id']

    def test_create_run(self):
        """
        {'code': 200, 'message': 'Success', 'success': True, 'data': {'debug': False, 'serverProjectId': None, 'serverProtocolId': None, 'serverUrl': None, 'serverToken': None, 'serverDeviceId': None, 'protocolId': '7294f1d0-bae6-4111-bf06-eaa3583fa011', 'labwareOffsets': None, 'actions': [], 'errors': [], 'pipettes': [], 'labware': [], 'startDate': None, 'finishDate': None, 'id': '3b643506-0b60-4a2c-a80a-89feb5ced872', 'status': 'idle', 'current': True, 'currentCommandIndex': -1, 'synced': False, 'createDate': '2024-10-21T07:57:47.000Z', 'updateDate': '2024-10-21T07:57:47.000Z', 'deleteDate': None}}
        """
        resp = sdk.create_run(
            protocol_id=PROTOCOL_ID
        )

        assert resp.get('success')
        assert resp['data']['id']

        global RUN_ID
        RUN_ID = resp['data']['id']
        print(RUN_ID)

    # def test_run_until_stop(self):
    #     status = 'idle'

    #     while status not in ('stop', 'succeeded'):
    #         print(sdk.run_action(
    #             RUN_ID,
    #             ActionType.play
    #         ))
    #         status = sdk.get_run(RUN_ID)['data']['status']
    #         while status == 'running':
    #             status = sdk.get_run(RUN_ID)['data']['status']
    #             print(status)
    #             time.sleep(0.1)

    #         if status in ('stop', 'succeeded'):
    #             return
