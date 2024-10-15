

import os
import logging
from config import config


def init_logger():

    if not os.path.exists(config['log_path']):
        os.makedirs(config['log_path'])
    fileHandler = logging.FileHandler(
        os.path.join(
            config['log_path'],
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


def init_everything():
    init_logger()
