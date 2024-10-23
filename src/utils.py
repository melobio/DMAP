

import os
import logging
from config import config


def init_logger():

    if not os.path.exists(config['LOG_PATH']):
        os.makedirs(config['LOG_PATH'])
    fileHandler = logging.FileHandler(
        os.path.join(
            config['LOG_PATH'],
            'app.log'
        )
    )
    streamHandler = logging.StreamHandler()
    streamHandler.setLevel(logging.DEBUG)
    log_formatter = logging.Formatter(
        "%(asctime)s [%(processName)s: %(process)d] [%(threadName)s: %(thread)d] [%(levelname)s] %(name)s: %(message)s"
    )
    streamHandler.setFormatter(log_formatter)
    fileHandler.setFormatter(log_formatter)

    logging.basicConfig(
        handlers=[
            fileHandler,
            streamHandler,
        ],
        level=config.get("log_level", logging.INFO),
        force=True
    )

def tips_test(pos):
    import mgi_alphatool
    ctx = mgi_alphatool.init('alphatool')
    tips200_1 = ctx.load_labware('mdk_96_filtertiprack_200ul', pos)
    # Pipettes
    right_pipette = ctx.load_pipette("p200_multi", "left")
    right_pipette.pick_up_tip(tips200_1[0])
    ctx.pause(2)
    right_pipette.drop_tip(tips200_1[0])
    json_data = ctx._export()
    return json_data
def init_everything():
    init_logger()
