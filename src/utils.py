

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
    log_formatter = logging.Formatter(
        "%(asctime)s [%(processName)s: %(process)d] [%(threadName)s: %(thread)d] [%(levelname)s] %(name)s: %(message)s"
    )
    fileHandler.setFormatter(log_formatter)

    logging.basicConfig(handlers=[fileHandler], level=logging.INFO)


def init_everything():
    init_logger()
