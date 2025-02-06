
import sys
import os
sys.path.append(
    os.path.abspath(
        os.path.dirname(os.path.dirname(__file__))
    )
)

import json
import logging
from src.llm_utils.utils import get_llm_client, LLMType
from src.llm_utils.zhipu import try_parse_json_object


LEVEL = logging.INFO

logging.basicConfig(level=LEVEL)


EXPERIMENT_TYPE_PROMPT = """According to the user's contextual dialogue, you need to extract and summary the information needed for biological sequence retrieval.
You just need to summarize the extracted information and reply to me with a complete biological information description. You can think of it as rewriting a clear query. The result needs to be returned in json format.

Note:
1) The biological information description must be complete and professional. If it is a variant, strain, isolate, etc., just extract it directly. Remember not to use brackets or other additional descriptions.
2) Attention! If the user does not mention it, please reply null, do not guess the user's intention!
3) Strain must be abbreviated as "str.", substrain must be abbreviated as "substr.", subspecies must be abbreviated as "subsp.", and varieties must be abbreviated as "var.".
4) When extracting user information, do not modify punctuation marks, especially periods, brackets, dashes, underscores, qual sign, space etc.

Example1:
User:Species identification of Salmonella enterica subspecies enterica serovar Uganda varieties 15+
Assistant: {"species_information":["Salmonella enterica subspecies enterica serovar Uganda varieties 15+"]}
----------
Example2:
User:Species identification of Salmonella enterica subspecies enterica serovar Uganda varieties 15+ and Francisella tularensis subsp. novicida.
Assistant: {"species_information":["Salmonella enterica subspecies enterica serovar Uganda varieties 15+","Francisella tularensis subsp. novicida"]}
----------
Example3:
User: I want to conduct a multiplex PCR species identitifcation experiment for Influenza A virus (A/pika/Qinghai/BI/2007(H5N1)).
Assistant: {"species_information":["Influenza A virus (A/pika/Qinghai/BI/2007(H5N1))"]}
----------
User: I want to conduct a multiplex PCR species identitifcation experiment for Helicobacter pylori NCTC 11637 = CCUG 17874 = ATCC 43504 = JCM 12093.
Assistant: {"species_information":["Helicobacter pylori NCTC 11637 = CCUG 17874 = ATCC 43504 = JCM 12093"]}
"""

CONVERSATION = "I want to conduct a multiplex PCR species identitifcation experiment for Helicobacter pylori NCTC 11637 = CCUG 17874 = ATCC 43504 = JCM 12093"



def load_config():
    import os
    import pathlib
    os.path.dirname(__file__)
    with open(pathlib.Path(__file__).parent / "test_api_config.json") as f:
        config = json.load(f)
    return config


def test_azure():
    config = load_config()
    client = get_llm_client(
        config['azure']['API_KEY'],
        config['azure']['BASE_URL'],
        api_version=config['azure']['AZURE_API_VERSION'],
    )
    response = client.chat.completions.create(
        messages=[
            {"role": "system", "content": EXPERIMENT_TYPE_PROMPT},
            {"role": "user", "content": 
             f"""##user's contextual dialogue:
             '''
             {CONVERSATION}
             '''
             """},
        ],
        response_format={"type": "json_object"},
        model=config['azure']['AZURE_MODEL'],
    )

    # content = json.loads(response.to_dict()['choices'][0]['message']['content'])
    content = response.choices[0].message.content
    json_info, content = try_parse_json_object(content)
    assert "species_information" in content

    assert len(content["species_information"]) > 0

    print(content['species_information'])


def test_qwen():
    config = load_config()
    client = get_llm_client(
        config['qwen']['API_KEY'],
        config['qwen']['BASE_URL'],
        LLMType.QWEN,
    )
    response = client.chat.completions.create(
        messages=[
            {"role": "system", "content": EXPERIMENT_TYPE_PROMPT},
            {"role": "user", "content": 
             f"""##user's contextual dialogue:
             '''
             {CONVERSATION}
             '''
             """},
        ],
        response_format={"type": "json_object"},
        model=config['qwen']['QWEN_MODEL'],
    )

    # content = json.loads(response.to_dict()['choices'][0]['message']['content'])
    content = response.choices[0].message.content
    json_info, content = try_parse_json_object(content)
    assert "species_information" in content

    assert len(content["species_information"]) > 0

    print(content['species_information'])



def test_zhipu():
    config = load_config()
    client = get_llm_client(
        config['zhipu']['API_KEY'],
        config['zhipu']['BASE_URL'],
        LLMType.ZHIPU,
    )
    response = client.chat.completions.create(
        messages=[
            {"role": "system", "content": EXPERIMENT_TYPE_PROMPT},
            {"role": "user", "content": 
             f"""##user's contextual dialogue:
             '''
             {CONVERSATION}
             '''
             """},
        ],
        response_format={"type": "json_object"},
        model=config['zhipu']['ZHIPU_MODEL'],
    )

    print(response.to_dict())

    content = response.choices[0].message.content
    json_info, content = try_parse_json_object(content)
    print(content)

    assert "species_information" in content

    assert len(content["species_information"]) > 0

    print(content['species_information'])


def test_deepseek():
    config = load_config()
    client = get_llm_client(
        config['deepseek']['API_KEY'],
        config['deepseek']['BASE_URL'],
        LLMType.DEEPSEEK,
    )
    response = client.chat.completions.create(
        messages=[
            {"role": "system", "content": EXPERIMENT_TYPE_PROMPT},
            {"role": "user", "content":
             f"""##user's contextual dialogue:
             '''
             {CONVERSATION}
             '''
             """},
        ],
        response_format={"type": "json_object"},
        model=config['deepseek']['MODEL'],
    )

    # content = json.loads(response.to_dict()['choices'][0]['message']['content'])
    reasoning_content = getattr(response.choices[0].message, 'reasoning_content', None)
    print(reasoning_content)
    content = response.choices[0].message.content
    print(content)
    # json_info, content = try_parse_json_object(content)
    # assert "species_information" in content

    # assert len(content["species_information"]) > 0

    # print(content['species_information'])
