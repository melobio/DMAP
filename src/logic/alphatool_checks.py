

import logging
import traceback
import mgi_alphatool
from openai.types.chat import ChatCompletionSystemMessageParam, ChatCompletionUserMessageParam
from llm_utils.utils import get_llm_chat_completion


logger = logging.getLogger(__name__)


GET_PANEL_LIST_PROMPT = """
我会给你一段有关实验操作顺序的文字描述, 请把里面所有涉及到的几号槽位或几号板位提取出来.
## 规则
1. 只槽位号或板位号, 不要其他内容
2. 返回格式为: [1, 2, 3, 4, 5]
3. 如果没有槽位号或板位号, 返回空列表
4. 板位号请勿重复
"""


def tips_test(pos: int):
    ctx = mgi_alphatool.init('alphatool')
    tips200_1 = ctx.load_labware('mdk_96_filtertiprack_200ul', pos)
    # Pipettes
    right_pipette = ctx.load_pipette("p200_multi", "left")
    right_pipette.pick_up_tip(tips200_1[0])
    ctx.pause(2)
    right_pipette.drop_tip(tips200_1[0])
    right_pipette.move_to(tips200_1[0])
    json_data = ctx._export()
    return json_data


def get_panel_list_from_txt(txt_content: str) -> list[int]:
    """使用LLM从txt文件中读取panel列表"""
    initial_prompt = [
        ChatCompletionSystemMessageParam(
            content=GET_PANEL_LIST_PROMPT,
            role='system',
            name='system',
        ),
        ChatCompletionUserMessageParam(
            content=txt_content,
            role='user',
            name='user',
        )
    ]
    llm_resp = get_llm_chat_completion(initial_prompt)
    if not llm_resp.choices:
        return []
    try:
        content = llm_resp.choices[0].message.content
        if not content:
            return []
        panel_list = eval(content)
    except Exception:
        logger.error(f"get_panel_list_from_txt error: {traceback.format_exc()}")
        return []
    else:
        return panel_list
