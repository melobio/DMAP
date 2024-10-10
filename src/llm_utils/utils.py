
from enum import EnumType
from typing import Any


class LLMType(EnumType):
    AZURE = 'azure'
    QWEN = 'qwen'
    ZHIPU = 'zhipu'


def get_llm_client(
    api_key: str,
    base_url: str,
    llm_type: LLMType = LLMType.AZURE, # type: ignore
    **kwargs,
    ) -> Any:
        """根据llm_type获取llm客户端
        Get llm client according to llm_type and initial client
        """
        if llm_type == LLMType.AZURE:
            import openai
            from openai.lib.azure import AzureOpenAI
            client = AzureOpenAI(api_key=api_key, azure_endpoint=base_url, **kwargs)
        elif llm_type == LLMType.QWEN:
            # compatible with openai
            import openai
            client = openai.Client(api_key=api_key, base_url=base_url, **kwargs)
            # or dashscope sdk
        elif llm_type == LLMType.ZHIPU:
            import openai
            client = openai.Client(api_key=api_key, base_url=base_url, **kwargs)
            # or zhipuai sdk
            # import zhipuai
            # client = zhipuai.ZhipuAI(api_key=api_key, base_url=base_url, **kwargs)
        else:
            raise NotImplementedError(f"Unsupported LLM type: {llm_type}")
        return client


def get_llm_from_config(config: dict, llm_type: LLMType = LLMType.AZURE) -> Any: # type: ignore
    """
    根据配置获取llm客户端
    Get llm client from config
    """
    llm_type = config.get('default_llm') or llm_type
    client_kwargs = {}
    for k, v in config.items():
         if k.startswith(f"{llm_type}_"):
              key = k.replace(f"{llm_type}_", '')
              client_kwargs[key] = v
    client_kwargs.pop('model', None)
    return get_llm_client(llm_type=llm_type, **client_kwargs)
