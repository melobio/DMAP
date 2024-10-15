

import os
import json

CONFIG_PATH = os.environ.get('CONFIG_PATH') or 'config.json'
CONFIG_EXAMPLE = {
    'LOG_LEVEL': 'INFO',
    'log_path': '../logs',
    "default_llm": "azure",
    "azure_api_key": "",
    "azure_base_url": "",
    "azure_model": "gpt-4o",
    "azure_api_version": "2024-02-15-preview",
    "qwen_api_key": "",
    "qwen_base_url": "https://dashscope.aliyuncs.com/compatible-mode/v1",
    "qwen_model": "qwen-plus",
    "zhipu_api_key": "",
    "zhipu_base_url": "https://open.bigmodel.cn/api/paas/v4/",
    "zhipu_model": "glm-4-plus"
}


def load_config():
    if os.path.exists(CONFIG_PATH):
        with open(CONFIG_PATH) as f:
            config = json.load(f)
    else:
        config = CONFIG_EXAMPLE.copy()
    # load variable from environment in case for docker/k8s usage 从环境变量中获取

    for key in config.keys():
        if key.upper() in os.environ:
            config[key.lower()] = os.environ.get(key)
    return config


config = load_config()
