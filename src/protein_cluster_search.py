import pandas as pd
import os
import json
import re
from llm_utils.utils import get_llm_chat_completion
import logging
from Bio import Entrez
from Bio.Seq import Seq
from protein_mutation_search import cluster_proteins, protein_seq_reverse_translate, save_to_fasta, search_uniprot_one, search_cluster_uniport_protein

# Set logging level
logging.basicConfig(format='%(levelname)s:%(message)s', level=logging.INFO)
# Disable debug logs for requests library
logging.getLogger('urllib3').setLevel(logging.WARNING)
logging.getLogger('requests').setLevel(logging.WARNING)

Entrez.email = "912837656@qq.com"
Entrez.api_key = "24e5b06635f7b32dbd9b89c178a3caf3f009" #"db4b31edb00e220c3dd378908403eddbc308"
logging.basicConfig(format='%(levelname)s:%(message)s', level=logging.DEBUG)

def protein_cluster_search(instruction, stage):
    protein_cluster_system_prompt = """
    This search agent is designed to help with protein sequence analysis and clustering.
    It involves:
    1. Extracting protein search parameters from user input
    2. Searching for protein sequences from UniProt
    3. Allowing users to select length criteria
    4. Clustering similar sequences
    5. Generating DNA sequences through reverse translation
    The process is interactive and allows users to refine their search parameters.
    """

    # Stage 1: Only extract protein_name, prompt for organism
    if stage == 1:
        stage += 1

        protein_cluster_dict = {
            "protein_name": ""
        }

        parameter_extract_prompt = """Based on the user's contextual dialogue, you need to perform information extraction. The information to be extracted includes:
1. protein_name (If the protein name mentioned by the user in the conversation is an abbreviation, please return its full name. Return null if the protein name was not mentioned in the user conversation)

The results should be returned to me in JSON format.
Example is shown below:
'''json
{  
  "protein_name": "luciferase"  
}
'''
"""
        conversation = instruction['conversation']
        conversation_str = "\n\n".join([i["role"] + ':\n' + i['content'] for i in conversation])
        parameter_response = get_llm_chat_completion(
            messages=[
                {"role": "system", "content": parameter_extract_prompt},
                {"role": "user", "content": conversation_str}
            ],
            response_format={"type": "json_object"},
        )
        experiment_info_json_data = extract_json_response(parameter_response)
        protein_cluster_dict["protein_name"] = experiment_info_json_data["protein_name"]
        option_list = [
            {"title": 'Organism', "options": [], "type": ["single", "input"], "key": 'organism', "value": [None]}
        ]
        name = protein_cluster_dict["protein_name"]
        print('name:', protein_cluster_dict["protein_name"])
        response = f'You want to search for the protein: {name}. Please provide the organism information to continue.'
        return {
            "response": response,
            "operations": option_list,
            "stage": stage,
            "search_type": "protein_cluster_type",
            "data": {"protein_cluster_dict": protein_cluster_dict},
            "state": 'continue'
        }


    # Stage 2: Get organism, then search proteins and prompt for length range
    elif stage == 2:
        stage += 1
        
        # Get protein cluster dict from previous stage
        protein_cluster_dict = instruction['instruction']['data']['protein_cluster_dict']
        name = protein_cluster_dict["protein_name"]

        # Get user input for organism
        protein_cluster_dict["Organism"] = instruction['instruction']["organism"]
        logging.info(f'protein_cluster_dict：{protein_cluster_dict}')

        if not protein_cluster_dict["Organism"] or protein_cluster_dict["Organism"][0].lower() == 'none':
            return {
                "response": "Please provide a valid organism name.",
                "stage": 1,
                "search_type": "protein_cluster_type",
                "data": {"protein_cluster_dict": protein_cluster_dict},
                "state": 'continue'
            }

        temp_O = protein_cluster_dict["Organism"][0]
        print('name:', name)
        
        # Search using UniProt
        protein_info, data_list = search_uniprot_one(name, temp_O, None)
        logging.info(f'Search results count: {len(data_list)}')
        
        if len(data_list) == 0:
            response = f'Sorry, no search results found for protein {name} in UniProt. You can manually upload a plasmid modification gene file related to protein {name}, or adjust the name and search again.'
            return {
                "response": response, 
                "operations": [
                    {"title": "Upload Gene File", "options": [], "type": ["file"], "key": "gene_path", "value": []}
                ], 
                "stage": stage,
                "search_type": "protein_cluster_type",
                "data": {"protein_cluster_dict": protein_cluster_dict}, 
                "state": 'continue'
            }

        # Store search results in protein_cluster_dict
        protein_cluster_dict["search_results"] = data_list
        
        # Calculate length range from results
        lengths = [int(item.get('Length', 0)) for item in data_list]
        min_available = min(lengths) if lengths else 0
        max_available = max(lengths) if lengths else 0
        
        response = f'Found {len(data_list)} protein sequences for {name} in {temp_O}.\n'
        response += f'Available sequence length range is from {min_available} to {max_available} amino acids.\n'
        response += 'Please specify your desired length range:'
        
        option_list = [
            {"title": 'Minimum Length', "options": [], "type": ["single", "input"], "key": 'min_length', "value": [str(min_available)]},
            {"title": 'Maximum Length', "options": [], "type": ["single", "input"], "key": 'max_length', "value": [str(max_available)]}
        ]
        
        return {
            "response": response,
            "operations": option_list,
            "stage": stage,
            "search_type": "protein_cluster_type",
            "data": {"protein_cluster_dict": protein_cluster_dict},
            "state": 'continue'
        }

    # Stage 3: Filter by length and process sequences
    elif stage == 3:
        stage += 1
        protein_cluster_dict = instruction['instruction']['data']['protein_cluster_dict']
        
        # Get length range from user input
        min_length = int(instruction['instruction'].get('min_length', [0])[0])
        max_length = int(instruction['instruction'].get('max_length', [float('inf')])[0])
        
        # Get protein name and organism from previous stages
        protein_name = protein_cluster_dict["protein_name"]
        organism = protein_cluster_dict["Organism"][0]
        
        # Generate unique request ID
        req_id = generate_request_id()
        cluster_dir = '/reference_data/protein_cluster_data'
        try:
            # Call the integrated search_cluster_uniport_protein function
            result = search_cluster_uniport_protein(
                protein_name=protein_name,
                organism=organism,
                min_length=min_length,
                max_length=max_length,
                cluster_dir=cluster_dir,
                size=500,  
                req_id=req_id
            )
            
            # Update protein_cluster_dict with results
            protein_cluster_dict['results'] = result
            
            # 构建详细的文件路径信息
            cluster_fasta = os.path.join(result['cluster_dir'], f"cluster_result_{req_id}.fasta")
            # cluster_clstr = os.path.join(result['cluster_dir'], f"cluster_result_{req_id}.clstr")
            
            file_paths_info = {
                'original_protein_sequences': result['fasta_file'],
                'cluster_directory': result['cluster_dir'],
                'clustered_protein_sequences': cluster_fasta,
                # 'cluster_analysis_file': cluster_clstr,
                'dna_sequences': result['dna_fasta_file'],
                'request_id': req_id
            }
            
            response = f"Successfully processed protein sequences for {protein_name}:\n"
            response += f"- Organism: {organism}\n"
            response += f"- Length range: {min_length} to {max_length} amino acids\n"
            response += f"- Request ID: {req_id}\n\n"
            response += f"Generated files:\n"
            response += f"1. Original protein sequences: {result['fasta_file']}\n"
            response += f"2. Clustered protein sequences: {cluster_fasta}\n"
            response += f"3. DNA sequences: {result['dna_fasta_file']}"
            
            return {
                "response": response,
                "operations": [],
                "stage": stage,
                "search_type": "protein_cluster_type",
                "data": {
                    "protein_cluster_dict": protein_cluster_dict,
                    "result_files": result,
                    "file_paths": file_paths_info
                },
                "state": 'stop'
            }
            
        except Exception as e:
            logging.error(f"Error in search_cluster_uniport_protein: {str(e)}")
            return {
                "response": f"Error processing sequences: {str(e)}. Please try adjusting your search parameters.",
                "stage": 2,  # Go back to length selection
                "search_type": "protein_cluster_type",
                "data": {"protein_cluster_dict": protein_cluster_dict},
                "state": 'continue'
            }

    else:
        return {
            "response": "Invalid stage",
            "stage": 1,
            "search_type": "protein_cluster_type",
            "state": 'stop'
        }

def extract_json_response(response):
    experiment_info_dict = response.choices[0].message.content
    try:
        return json.loads(experiment_info_dict)
    except:
        match = re.search(r'```json\n(.*?)\n```', experiment_info_dict, re.DOTALL)
        if match:
            experiment_info_json_str = match.group(1)
            experiment_info_json_data = json.loads(experiment_info_json_str)
        else:
            print("GPT JSON parsing error:", experiment_info_dict)
            exit()
        return experiment_info_json_data

def generate_request_id():
    import uuid
    return str(uuid.uuid4())[:8]

