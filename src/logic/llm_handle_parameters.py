

import json
from ..llm_utils.utils import get_llm_chat_completion


def optimize_parameters(command_info: dict):
    """
    After detecting an exception, modify the parameters of the action and then let the machine execute it again
    """
    params = command_info.get("params", {})
    dc = {
        "commandType": command_info.get("commandType"),
        "volume": params.get("volume"),
        "flowRate": params.get("flowRate"),
        "height": params.get("wellLocation", {}).get("offset", {}).get("z")
    }
    instruction = f"""**Experimental Background:**

Default settings for the current experimental protocol are as follows:

- **Command Type:** {dc["commandType"]}
- **Volume:** {dc['volume']} μL
- **Flow Rate:** {dc['flowRate']} μL/s
- **Position:** {dc['height']} mm

These settings apply to the initial configuration of the experiment.

During the mixing operation, it was observed that the solution did not mix thoroughly, possibly due to suboptimal parameter settings.

# Adjustment Goals:
The following parameters should be optimized to achieve thorough mixing:

1) **Priority Adjustment of Volume:** Increase the volume by 5-10 μL on the original basis,

2) **Adjustment of flowRate:** Adjust the flowRate to 80-120 μL/s, with the maximum being 200 μL/s.

3) Aspiration/Dispensing Position Adjustment:

    The adjustment of height is determined by the commandType:

    If Aspirate: Maintain a fixed height of 1 mm from the bottom.
    If Dispense: Adjust to between 2 and 4 mm, with a focus on testing the extreme values (2 mm and 4 mm) to optimize liquid exchange.

please provide the optimized parameters in the following JSON format with the following keys:commandType,volume,flowRate,height like this: "commandType":"aspirate","volume": 25.0, "flowRate": 5.0,"height": 3.
"""
    messages = [
        {"role": "system", "content": "You are an AI assistant that helps people find information."},
        {"role": "user", "content": instruction}
    ]

    response = get_llm_chat_completion(
        messages,
        response_format={"type": "json_object"},
        temperature=1.5,
        top_p=0.90,
        max_tokens=16384
    )
    # Parse the output content into a dictionary
    output_content = json.loads(response.choices[0].message.content)
    print(output_content)
    # Update the input dictionary with the optimized parameters
    params.update({
        "volume": output_content.get("volume"),
        "flowRate": output_content.get("flowRate"),
    })
    # Update height to z of the offset of wellLocation inside params
    command_info["params"]["wellLocation"]["offset"]["z"] = output_content.get("height")

    return command_info
