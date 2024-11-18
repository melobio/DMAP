
import sys
import src
from fastapi.testclient import TestClient

sys.path.append(
    src.__path__[0]
)


from src.app_dev import app, init_everything
from src.logic.experiment import EXPERIMENT_KEY_PREFIX

init_everything(app)
experiment_manager = app.state.experiment_manager

conversation_uuid = 'test123'


class TestExperiment:

    # def test_get_experiment_by_conversation(self):
    #     # test new create
    #     experiment = experiment_manager.get_experiment_by_conversation(
    #         conversation_uuid
    #     )

    #     assert experiment.conversation_uuid == conversation_uuid
    #     assert experiment.status == 'idle'

    #     experiment_uuid = experiment.uuid

    #     assert experiment_manager.get_experiment_by_conversation(
    #         conversation_uuid).uuid == experiment_uuid

    #     # remove experiment
    #     experiment_manager.conversations.pop(conversation_uuid)
    #     experiment_manager.redis_conn.delete(EXPERIMENT_KEY_PREFIX + experiment.uuid)

    # def test_experiment_update_time(self):
    #     import time
    #     from datetime import datetime, timedelta

    #     experiment = experiment_manager.get_experiment_by_conversation(
    #         conversation_uuid
    #     )
    #     time.sleep(3)

    #     # import ipdb; ipdb.set_trace()
    #     n_experiment = experiment_manager.load_experiment(
    #         experiment.uuid,
    #     )

    #     assert datetime.fromisoformat(
    #         n_experiment.update_time
    #     ) - datetime.fromisoformat(
    #         experiment.update_time
    #     ) < timedelta(seconds=3)

    #     experiment_manager.conversations.pop(conversation_uuid)
    #     experiment_manager.redis_conn.delete(EXPERIMENT_KEY_PREFIX + experiment.uuid)

#     def test_get_panel_list(self):
#         from src.logic.alphatool_checks import get_panel_list_from_txt

#         txt_content = """
# 版位布局：
#     (1) 将20μL的opentrons_96_tiprack_20ul吸头架放在2号和4号槽位。
#     (2) 将温控模块放在3号槽位，并在温控模块上放一个200μL的biorad_96_wellplate_200ul_pcr板。
#     (3) 将一个200μL的biorad_96_wellplate_200ul_pcr孔板放在1号槽位。
#     (4) 将热循环仪模块放在7号槽位，并在热循环仪模块上放一个200μL的biorad_96_wellplate_200ul_pcr板。
#     (5) 使用P20多通道移液器，装在左侧，并使用2号和4号槽位的吸头架。
# """
#         panel_list = get_panel_list_from_txt(txt_content)

#         assert sorted(panel_list) == [1, 2, 3, 4, 7]

    # def test_create_experiment_by_url(self):
    #     client = TestClient(app)
    #     response = client.post(
    #         '/api/conversation/experiment',
    #         json={
    #             "conversation_uuid": conversation_uuid,
    #             "protocol_path": ['/Users/gala/work/Genomics/code/pcr-agent/tests/protocol_debug.json', ],
    #             "panel_list": ['/Users/gala/work/Genomics/code/pcr-agent/tests/test_panel.txt', ]
    #         }
    #     )

    #     assert response.status_code == 200
    #     assert response.json()['code'] == 200

    def test_experiment(self):
        client = TestClient(app)
        response = client.post(
            '/api/conversation/experiment',
            json={
                "conversation_uuid": conversation_uuid,
                "protocol_path": ['/Users/gala/work/Genomics/code/pcr-agent/tests/protocol_debug.json', ],
                "panel_list": ['/Users/gala/work/Genomics/code/pcr-agent/tests/test_panel.txt', ]
            }
        )

        assert response.status_code == 200
        assert response.json()['code'] == 200
