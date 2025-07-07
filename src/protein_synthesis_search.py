import uvicorn
from Bio import Entrez
import os
import pandas as pd
import requests
import openai
import json
import re
import logging
import traceback
import ast
import subprocess
from urllib.parse import quote
from llm_utils.utils import get_llm_chat_completion
import uuid
import yaml
from typing import Optional, Union, List, Dict, Any, overload, Tuple
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Seq import translate
from pycdhit import cd_hit, read_clstr
from codon_optimize import optimize_sequence
from oligo import run_omega, create_primer_fasta
import stat
import primerize

os.environ["CD_HIT_DIR"] = "./cd-hit-v4.6.8-2017-1208"
# 动态为 cd-hit 添加执行权限
cd_hit_exe_path = os.path.join("./cd-hit-v4.6.8-2017-1208", "cd-hit")
if os.path.exists(cd_hit_exe_path):
    st = os.stat(cd_hit_exe_path)
    os.chmod(cd_hit_exe_path, st.st_mode | stat.S_IEXEC)

# 设置日志级别
logging.basicConfig(format='%(levelname)s:%(message)s', level=logging.INFO)
# 关闭 requests 库的调试日志
logging.getLogger('urllib3').setLevel(logging.WARNING)
logging.getLogger('requests').setLevel(logging.WARNING)

Entrez.email = "912837656@qq.com"
Entrez.api_key = "24e5b06635f7b32dbd9b89c178a3caf3f009" #"db4b31edb00e220c3dd378908403eddbc308"
logging.basicConfig(format='%(levelname)s:%(message)s', level=logging.DEBUG)
# protein engineering search tool
def protein_synthesis_search(instruction, stage):

    if stage == 1:
        stage += 1
        
        protein_synthesis_dict = {
            "Experiment_Direction": "DNA Assembly",
            "protein_name": "",
            "Organism":"",
            "Gene_Names":"",
            "Length":"",
        }
        
        experiment_type_prompt = """Based on the user's contextual dialogue, you need to perform information extraction. The information to be extracted includes:  
1.protein_name (If the protein name mentioned by the user in the conversation is an abbreviation, please return its full name. Return null if the protein name was not mentioned in the user conversation)   

The results should be returned to me in JSON format.  
Example is shown below:
'''json
{  
  "protein_name": 'luciferase',   
}
''' 
"""
        conversation = instruction['conversation']
        conversation_str = "\n\n".join([i["role"] + ':\n' + i['content'] for i in conversation])
        experiment_info_response = get_llm_chat_completion(
            messages=[
                {"role": "system", "content": experiment_type_prompt},
                {"role": "user", "content": conversation_str}
            ],
            response_format={"type": "json_object"},
        )
        logging.info(f"LLM raw response for protein name extraction: {experiment_info_response}")
        experiment_info_json_data = extract_json_response(experiment_info_response)
        logging.info(f"Parsed JSON data: {experiment_info_json_data}") 
        # protein_synthesis_dict["protein_name"] = experiment_info_json_data["protein_name"]
        protein_synthesis_dict["protein_name"] = experiment_info_json_data.get("protein_name", "")
        option_list = [
                {"title": 'Organism', "options": [], "type": ["single", "input", "text"], "key":'Organism',
                 "value": [None]},
                {"title": 'Gene_name', "options": [], "type": ["single", "input","text"], "key": 'Gene_name',
                 "value": [None]},
                {"title": 'Protein_length', "options": [], "type": ["single", "input","text"], "key": 'Protein_length',
                 "value": [None]}]
        name = protein_synthesis_dict["protein_name"]
        print('name:', protein_synthesis_dict["protein_name"])
        response = f'In order to search more accurately, if you know the Organism, Gene Names, Length and other information related to the protein {name}, please provide it to us,If you do not know the relevant information, you can click submit directly and we will return the search results to you.'
        return {"response": response, "operations":option_list,
                    "stage": stage, "search_type": "protein_synthesis_type",
                   "data":{"protein_synthesis_dict": protein_synthesis_dict},  "state": 'continue'}
    
    elif stage == 2:
        stage += 1
        protein_synthesis_dict = instruction['instruction']['data']['protein_synthesis_dict']
        logging.info(f'protein_synthesis_dict：{protein_synthesis_dict}')
        name = protein_synthesis_dict["protein_name"]

        protein_synthesis_dict["Organism"] = instruction['instruction']["Organism"]
        protein_synthesis_dict["Gene_Names"] = instruction['instruction']["Gene_name"]
        protein_synthesis_dict["Length"] = instruction['instruction']["Protein_length"]
        logging.info(f'protein_synthesis_dict：{protein_synthesis_dict}')

        temp_O = protein_synthesis_dict["Organism"][0]
        temp_n = protein_synthesis_dict["Gene_Names"][0]
        temp_l = protein_synthesis_dict["Length"][0]
        print('name:',name)
        
        protein_info, data_list = search_uniprot_one(name, temp_O, temp_n)
        logging.info(f'搜索结果数量 {len(data_list)}')
        
        if len(data_list) == 0:
            response = f'Sorry, no results were found for the protein "{name}" on UniProt with the provided criteria. Please adjust the name or other filters and search again.'
            return {"response": response, "operations":[], "stage": 1, # Return to stage 1 to search again
                     "search_type": "protein_synthesis_type",
                    "data":{}, "state": 'continue'}

        else:
            # 直接进入蛋白质合成流程
            protein_synthesis_dict["search_results"] = data_list
            # protein_mutation_dict["workflow_type"] = "synthesis" # 强制设置为synthesis
            
            response = f'I found {len(data_list)} protein sequences related to "{name}". We will now proceed with the protein synthesis workflow. Please provide the desired length range for the protein sequences.'
            option_list = [
                {"title": "Minimum Length", "options": [], "type": ["single", "input"], "key": "min_length", "value": ["0"]},
                {"title": "Maximum Length", "options": [], "type": ["single", "input"], "key": "max_length", "value": ["1000"]}
            ]
            return {"response": response, "operations": option_list,
                    "stage": stage, "search_type": "protein_synthesis_type",
                    "data":{"protein_synthesis_dict": protein_synthesis_dict}, "state": 'continue'}
    
    elif stage == 3:
        stage += 1
        protein_synthesis_dict = instruction['instruction']['data']['protein_synthesis_dict']
        
        min_length = int(instruction['instruction'].get('min_length', [0])[0])
        logging.info(f'-------min_length: {min_length}')
        # 使用一个实际的大数代替无穷大
        max_length_str = instruction['instruction'].get('max_length', ['100000'])[0]
        max_length = int(max_length_str) if max_length_str and max_length_str.isdigit() else 100000
        logging.info(f'-------max_length: {max_length}')
        protein_name = protein_synthesis_dict["protein_name"]
        logging.info(f'-------protein_name: {protein_name}')
        organism = protein_synthesis_dict["Organism"][0]
        logging.info(f'-------organism: {organism}')
        req_id = str(uuid.uuid4())[:8]
        protein_synthesis_dict["req_id"] = req_id
        logging.info(f'-------req_id: {req_id}')
        try:
            # 1. 搜索和聚类蛋白质序列
            cluster_result = search_cluster_uniport_protein(
                protein_name=protein_name, organism=organism, min_length=min_length,
                max_length=max_length, size=500, req_id=req_id
            )
            protein_synthesis_dict['cluster_result'] = cluster_result
            logging.info(f'-------cluster_result: {cluster_result}')

             # 读取聚类后的fasta文件，计算代表序列的数量
            num_representatives = 0
            with open(cluster_result['dna_fasta_file'], "r") as f:
                for line in f:
                    if line.startswith(">"):
                        num_representatives += 1

            response = f"Clustering complete. Found {num_representatives} representative protein sequences.\n\nNow, please select the target organism for codon optimization."
            
            option_list = [
                {
                    "title": "Target Organism for Codon Optimization", 
                    "options": ["B.subtilis", "C.elegans", "D.melanogaster", "E. coli", "G.gallus", "H. sapiens", "M. musculus", "M.musculus domesticus", "S. cerevisiae"],
                    "type": ["single", "select"],
                    "key": "optimization_organism", 
                    "value": []
                }
            ]
            
            return {"response": response, "operations": option_list, "stage": stage,
                    "search_type": "protein_synthesis_type",
                    "data": {"protein_synthesis_dict": protein_synthesis_dict}, "state": 'continue'}

        except ValueError as e:
            logging.error(f"Error during clustering step: {str(e)}")
            return {"response": str(e),
                    "stage": stage - 1, "search_type": "protein_synthesis_type",
                    "data": {"protein_synthesis_dict": protein_synthesis_dict}, "state": 'continue'}
        except Exception as e:
            logging.error(f"Error during clustering step: {str(e)}")
            logging.error(traceback.format_exc())
            return {"response": f"An unexpected error occurred during clustering: {str(e)}. Please try adjusting your parameters.",
                    "stage": stage - 1, "search_type": "protein_synthesis_type",
                    "data": {"protein_synthesis_dict": protein_synthesis_dict}, "state": 'continue'}

    # NEW LOGIC: Stage 4 - 接收优化物种，执行优化，然后询问下游流程
    elif stage == 4:
        stage += 1 # 下一阶段是 5
        protein_synthesis_dict = instruction['instruction']['data']['protein_synthesis_dict']

        optimization_organism = instruction['instruction'].get('optimization_organism', ['E. coli'])[0]
        protein_synthesis_dict['optimization_organism'] = optimization_organism

        cluster_result = protein_synthesis_dict['cluster_result']
        req_id = protein_synthesis_dict['req_id']

        # 定义输出目录路径
        synthesis_output_dir = f"./reference_data/protein_synthesis_data_{req_id}"
        logging.info(f"Starting codon optimization for target organism: {optimization_organism}")
        os.makedirs(synthesis_output_dir, exist_ok=True)

        try:
            # 2. 密码子优化
            optimized_sequences, excel_file = optimize_sequence(
                fasta_file=cluster_result['dna_fasta_file'],
                output_dir=synthesis_output_dir,
                req_id=req_id,
                target_organism=optimization_organism
            )
            protein_synthesis_dict['optimized_sequences'] = optimized_sequences
            protein_synthesis_dict['optimized_excel'] = excel_file
                
            if not optimized_sequences:
                error_message = (
                    "Codon optimization resulted in an empty set of sequences. "
                    "This may be because no sequences from the clustering results fell within the acceptable DNA length range for synthesis (150-4000 bp). "
                    "Please go back and try different clustering parameters."
                )
                return {
                    "response": error_message, "stage": 2, 
                    "search_type": "protein_synthesis_type",
                    "data": {"protein_synthesis_dict": protein_synthesis_dict}, "state": 'continue'
                }
            
            protein_name = protein_synthesis_dict["protein_name"]

            response = f"Successfully completed protein clustering and codon optimization for {protein_name}.\n"
            response += f"Generated files:\n- Clustered protein sequences: {cluster_result['cluster_dir']}\n"
            response += "Please choose your desired downstream workflow for primer/oligo design."
                
            option_list = [
                {
                    "title": "Choose Downstream Workflow",
                    "options": ["PCA", "OMEGA"],
                    "type": ["single", "select"],
                    "key": "workflow_subtype",
                    "value": []
                }
            ]
                
            return {"response": response, "operations": option_list, "stage": stage,
                    "search_type": "protein_synthesis_type",
                    "data": {"protein_synthesis_dict": protein_synthesis_dict}, "state": 'continue'}
            
        except Exception as e:
            logging.error(f"Error during optimization step: {str(e)}")
            logging.error(traceback.format_exc())
            return {"response": f"An unexpected error occurred during optimization: {str(e)}.",
                    "stage": stage - 1, "search_type": "protein_synthesis_type",
                    "data": {"protein_synthesis_dict": protein_synthesis_dict}, "state": 'continue'}

    # Stage 5: 处理两个工作流的第二步操作
    elif stage == 5:
        stage += 1
        protein_synthesis_dict = instruction['instruction']['data']['protein_synthesis_dict']
        protein_synthesis_dict['workflow_subtype'] = instruction['instruction']['workflow_subtype'][0]
        workflow_subtype = protein_synthesis_dict['workflow_subtype']

        if workflow_subtype == "OMEGA":
            # Directly run OMEGA without plasmids
            optimized_sequences = protein_synthesis_dict['optimized_sequences']
            req_id = protein_synthesis_dict["req_id"]
            try:
                _, plasmid_fasta_path = add_plasmid_sequences(
                    optimized_sequences=optimized_sequences, plasmid_start="",
                    plasmid_end="", req_id=req_id
                )

                script_path = os.path.dirname(os.path.abspath(__file__))
                synthesis_data_dir = os.path.join("reference_data/protein_synthesis_data", req_id)
                omega_output_dir = os.path.join(synthesis_data_dir, "omega_output")
                cwd = os.getcwd()
                possible_primer_paths = [
                    os.path.join(cwd, '../omega/data/test_primers.csv'),
                    os.path.join(cwd, 'omega/data/test_primers.csv'),
                    './omega/data/test_primers.csv',
                    os.path.join(script_path, 'omega/data/test_primers.csv'),
                ]
                default_primers_path = None
                for path in possible_primer_paths:
                    if os.path.exists(os.path.abspath(path)):
                        default_primers_path = os.path.abspath(path)
                        break
                if default_primers_path is None:
                    raise FileNotFoundError("Could not find test_primers.csv")
                
                possible_config_paths = [
                    os.path.join(cwd, '../omega/configs/template.yml'),
                    os.path.join(cwd, 'omega/configs/template.yml'),
                    './omega/configs/template.yml',
                    os.path.join(script_path, 'omega/configs/template.yml'),
                ]
                config_path = None
                for path in possible_config_paths:
                    if os.path.exists(os.path.abspath(path)):
                        config_path = os.path.abspath(path)
                        break
                if config_path is None:
                    raise FileNotFoundError("Could not find template.yml")
                
                omega_results = run_omega(
                    function_name='genes', config_path=config_path, req_id=req_id,
                    input_seqs=plasmid_fasta_path, primers=default_primers_path,
                    output_dir=omega_output_dir, upstream_bbsite='AATG', downstream_bbsite='TTAG'
                )
                protein_synthesis_dict['omega_results'] = omega_results
                response = f"Successfully completed OMEGA synthesis workflow.\n- Omega results: {omega_results}\n\nAll files have been generated successfully!"
                
                # 修正路径，移除 'reference_data/' 前缀
                raw_paths = omega_results.values()
                final_paths = [p.replace('reference_data/', '', 1).lstrip('./') for p in raw_paths]

                return {"response": response, "operations": [], "stage": stage,
                        "search_type": "protein_synthesis_type",
                        "data": {"protein_synthesis_dict": protein_synthesis_dict, "protein_synthesis_seq_path": final_paths},
                        "state": 'stop'}
            except Exception as e:
                logging.error(f"Error in OMEGA workflow: {str(e)}")
                logging.error(traceback.format_exc())
                return {"response": f"Error during OMEGA workflow: {str(e)}. Please try again.",
                        "stage": stage - 1, "search_type": "protein_synthesis_type",
                        "data": {"protein_synthesis_dict": protein_synthesis_dict}, "state": 'continue'}
            
        elif workflow_subtype == "PCA":
            # Ask for plasmid sequences for the PCA workflow
            response = "The PCA workflow requires adding plasmid sequences to the optimized genes. Please provide them below:"
            option_list = [
                {"title": "Plasmid Start Sequence", "options": [], "type": ["single", "input", "text"], "key": "plasmid_start", "value": [""]},
                {"title": "Plasmid End Sequence", "options": [], "type": ["single", "input", "text"], "key": "plasmid_end", "value": [""]}
            ]
            return {"response": response, "operations": option_list, "stage": stage,
                    "search_type": "protein_synthesis_type",
                    "data": {"protein_synthesis_dict": [protein_synthesis_dict]}, "state": 'continue'}

    # Stage 6: 最终步骤 ( PCA合成)
    elif stage == 6:
        stage += 1 
        protein_synthesis_dict = instruction['instruction']['data']['protein_synthesis_dict']
        # workflow_subtype = protein_synthesis_dict.get('workflow_subtype')
        workflow_subtype = protein_synthesis_dict[0]['workflow_subtype']
        
    
        if workflow_subtype == "PCA":
            # This branch is for the PCA workflow after getting plasmid info
            plasmid_start = instruction['instruction'].get('plasmid_start', [''])[0]
            plasmid_end = instruction['instruction'].get('plasmid_end', [''])[0]
            optimized_sequences = protein_synthesis_dict[0]['optimized_sequences']
            req_id = protein_synthesis_dict[0]["req_id"]
            
            try:
                # Add plasmid sequences
                sequences_with_plasmid, _ = add_plasmid_sequences(
                    optimized_sequences=optimized_sequences, plasmid_start=plasmid_start,
                    plasmid_end=plasmid_end, req_id=req_id
                )
                
                # Define output directory for PCA results
                synthesis_output_dir = f"./reference_data/protein_synthesis_data_{req_id}"
                pca_output_dir = os.path.join(synthesis_output_dir, "pca_output")

                # Run Primerize
                pca_results = run_primerize_pca(
                    sequences_with_plasmid=sequences_with_plasmid,
                    req_id=req_id,
                    output_dir=pca_output_dir
                )

                protein_synthesis_dict[0]['pca_results'] = pca_results
                
                # 从pca_results中提取具体的文件路径
                pca_file_paths = []
                for seq_id, result_data in pca_results.items():
                    if result_data.get('status') == 'Success':
                        result_dir = result_data.get('path')
                        # Primerize的 .save(name='Primer') 会创建一个文件夹，里面有名为 'Primer.xls' 和 'Primer.txt' 的文件
                        xls_file = os.path.join(result_dir, 'Primer.xls')
                        txt_file = os.path.join(result_dir, 'Primer.txt')
                        if os.path.exists(xls_file):
                            pca_file_paths.append(xls_file)
                        if os.path.exists(txt_file):
                            pca_file_paths.append(txt_file)
                
                # 修正路径，移除 'reference_data/' 前缀
                final_paths = [p.replace('reference_data/', '', 1).lstrip('./') for p in pca_file_paths]

                response = f"Successfully completed PCA workflow:\n"
                response += f"- Added plasmid sequences.\n"
                response += f"- Primerize results saved in: {pca_output_dir}\n"
                response += "All files have been generated successfully!"

                return {"response": response, "operations": [], "stage": stage,
                        "search_type": "protein_synthesis_type",
                        "data": {"protein_synthesis_dict": protein_synthesis_dict,  "protein_synthesis_seq_path": final_paths},
                        "state": 'stop'}
            
            except Exception as e:
                logging.error(f"Error in PCA workflow: {str(e)}")
                logging.error(traceback.format_exc())
                return {"response": f"An error occurred during the PCA workflow: {str(e)}.",
                        "stage": 5, # Go back to asking for PCA/OMEGA
                        "search_type": "protein_synthesis_type",
                        "data": {"protein_synthesis_dict": protein_synthesis_dict}, "state": 'continue'}
        else:
            return {"response": f"Error: Synthesis workflow should have ended. Reached unexpected stage ({stage}).", 
                    "operations": [], "stage": stage, "search_type": "protein_synthesis_type", "state": "stop"}
    
    else:
        # 捕获任何意外的阶段值
        return {"response": f"Error: Reached an unknown stage ({stage}). Please restart the process.", 
                "operations": [], "stage": stage, "search_type": "protein_synthesis_type", "state": "stop"}


# def user_select_protein_ncbi_download(data_list):
#     # print(human_decision)

#     aa_download_path = './reference_data/' + data_list[0]['Entry'] + '.fasta'
#     dna_download_path = './reference_data/' + data_list[0]['Entry'] + '_dna.fasta'
#     download_path = []
#     aa_dna_content = []
    
#     for temp in data_list:
#         aa_download_path = './reference_data/' + temp['Entry'] + '.fasta'
#         with Entrez.efetch(db="protein", id=temp['Entry'], rettype="fasta", retmode="text") as handle:
#             content = handle.read()
#             aa_dna_content.append({'aa_seq':content})
#             with open(aa_download_path,'w') as f:
#                 f.write(content)

#         dna_seq = get_nucleotide_info(temp['Entry'], content)
#         if dna_seq != '':
#             dna_download_path = './reference_data/' + temp['Entry'] + '_dna.fasta'
#             with open(dna_download_path,'w') as f:
#                 f.write(f">{temp['Entry']}\n")
#                 f.write(dna_seq)
#             download_path.append(dna_download_path)

#             for i in range(len(aa_dna_content)):
#                 if temp['Entry'] in aa_dna_content[i]['aa_seq']:
#                     aa_dna_content[i]['dna_seq'] = dna_seq
#                     break
    
#     return aa_dna_content, download_path

# def user_select_protein_ncbi_download2(data_list,seq_list):
#     # print(human_decision)

#     aa_download_path = './reference_data/' + data_list[0]['Entry'] + '.fasta'
#     dna_download_path = './reference_data/' + data_list[0]['Entry'] + '_dna.fasta'
#     download_path = []
#     aa_dna_content = []
    
#     for temp in data_list:
#         aa_download_path = './reference_data/' + temp['Entry'] + '.fasta'
#         with Entrez.efetch(db="protein", id=temp['Entry'], rettype="fasta", retmode="text") as handle:
#             content = handle.read()
#             aa_dna_content.append({'aa_seq':content})
#             with open(aa_download_path,'w') as f:
#                 f.write(content)

#         # dna_seq = get_nucleotide_info(temp['Entry'], content)
#         dna_seq = seq_list[0]
#         if dna_seq != '':
#             dna_download_path = './reference_data/' + temp['Entry'] + '_dna.fasta'
#             with open(dna_download_path,'w') as f:
#                 f.write(f">{temp['Entry']}\n")
#                 f.write(dna_seq)
#             download_path.append(dna_download_path)

#             for i in range(len(aa_dna_content)):
#                 if temp['Entry'] in aa_dna_content[i]['aa_seq']:
#                     aa_dna_content[i]['dna_seq'] = dna_seq
#                     break
    
#     return aa_dna_content, download_path


def extract_json_response(response):
    # 从response中提取JSON内容
    experiment_info_dict = response.choices[0].message.content
    try:
        #if json.loads(experiment_info_dict):
        return json.loads(experiment_info_dict)
    except:
        match = re.search(r'```json\n(.*?)\n```', experiment_info_dict, re.DOTALL)
        if match:
            experiment_info_json_str = match.group(1)
            experiment_info_json_data = json.loads(experiment_info_json_str)
        else:
            print("GPT构造JSON错误，情况如下所示：\n",experiment_info_dict)
            exit()
        return experiment_info_json_data



# def get_nucleotide_info(name, aa_seq):
#     # 搜索nucleotide数据库
#     try:
#         handle = Entrez.esearch(db="nuccore", term=f'"{name}"[Protein] AND "complete cds"[Properties]', retmax=1)
#         record = Entrez.read(handle)
#         handle.close() # 确保关闭句柄
#         if record and record["IdList"]:
#             protein_id = record["IdList"][0]
#             # 获取nucleotide序列
#             handle = Entrez.efetch(db="nuccore", id=protein_id, rettype="fasta", retmode="text")
#             nucleotide_record = SeqIO.read(handle, "fasta")
#             handle.close() # 确保关闭句柄
#             dna_seq = str(nucleotide_record.seq)
#             return dna_seq
#         else:
#             return ""
#     except Exception as e:
#         logging.error(f"Error fetching nucleotide sequence: {str(e)}")
#         return ""

def search_uniprot_one(protein_name,Organism,Gene_Names,Entry_name=None, type=None):
    logging.info(f'-------搜索uniprot: {protein_name}, {Organism}, {Gene_Names}')
    if type:
        get_info_url = f"http://rest.uniprot.org/uniprotkb/search?query=%28id%3A{Entry_name}%29"
    else:
        query_parts = []
        logging.info(f'-------搜索uniprot: {protein_name}, {Organism}, {Gene_Names}')
        if protein_name:
            query_parts.append(f'(protein_name:{quote(protein_name)})')
        if Gene_Names:
            query_parts.append(f'(gene:{quote(Gene_Names)})')
        if Organism:
            query_parts.append(f'(organism_name:"{quote(Organism)}")')
        
        # 只有在有其他搜索条件时才添加reviewed:true，以提高结果质量
        if query_parts:
            query_parts.append('(reviewed:true)')
        
        if not query_parts:
            logging.error("搜索条件全部为空，无法进行搜索。")
            return [], []

        final_query = " AND ".join(query_parts)
        get_info_url = f"http://rest.uniprot.org/uniprotkb/search?query={final_query}&format=json"

    logging.info(f'-------搜索uniprot URL: {get_info_url}')
    response = requests.get(get_info_url)
    search_info_list = []
    data_list = []
    if response.status_code != 200:
        print("Error:", response.status_code)
        return search_info_list, data_list
        exit()

    # parse JSON
    data = response.json()
    logging.info(f'-------搜索uniprot: {data}')

    i = 0

    for data_info in data['results']:
        i += 1
        data_dict = {}
        search_info = {}
        data_dict["Function information"] = {}

        if 'comments' in list(data_info.keys()):
            for comments_ in data_info["comments"]:
                try:
                    if 'FUNCTION' in comments_["commentType"]:
                        data_dict["Function information"][comments_['commentType']] = comments_['texts'][0]['value']
                    elif 'CATALYTIC ACTIVITY' in comments_["commentType"]:
                        data_dict["Function information"][comments_['commentType']] = comments_['reaction']['name']
                    elif 'COFACTOR' in comments_["commentType"]:
                        data_dict["Function information"][comments_['commentType']] = comments_['cofactors'][0]['name']
                    elif 'ACTIVITY REGULATION' in comments_["commentType"]:
                        data_dict["Function information"][comments_['commentType']] = comments_['texts'][0]['value']
                except KeyError as e:
                    print(f"An error occurred: {e}")
                    traceback.print_exc()
        else:
            data_dict["Function information"] = "No further information provided"

        data_dict["Protein Sequence"] = data_info["sequence"]["value"]
        data_dict["Protein ID"] = data_info["primaryAccession"]
        data_dict["Protein Name fasta"] = data_info["uniProtkbId"]

        # A protein may have multiple DNA sequences or be inserted into some large gene sequence
        reference_dna_id = []
        for refs_ in data_info["uniProtKBCrossReferences"]:
            if "EMBL" == refs_["database"]:
                reference_dna_id.append(refs_["id"])
        data_dict["DNA List"] = reference_dna_id
        if "recommendedName" not in data_info["proteinDescription"]:
            protein_name = data_info["proteinDescription"]["submissionNames"][0]['fullName']["value"]
        else:
            protein_name = data_info["proteinDescription"]["recommendedName"]["fullName"]["value"]
        organism_name = data_info["organism"]["scientificName"]
        protein_len = data_info["sequence"]["length"]
        if data_dict["Function information"] == "No further information provided":
            print(data_dict["Function information"])

            search_info['Protein_name'] = protein_name
            search_info['Organism'] = organism_name
            search_info['Protein_length'] = protein_len
            search_info['Function_information'] = data_dict["Function information"]
        else:
            Function_content = '\n'.join(
                f'    {na_}:  {content}' for na_, content in data_dict["Function information"].items())
            search_info['Protein_name'] = protein_name
            search_info['Organism'] = organism_name
            search_info['Protein_length'] = protein_len
            search_info['Function_information'] = Function_content

        search_info_list.append(search_info)
        data_dict["Protein Name"] = protein_name
        data_dict["Organism"] = organism_name
        data_dict["Length"] = protein_len
        data_list.append(data_dict)
    logging.info(f"Extracted functional information: {data_list}")
    return search_info_list, data_list



def search_cluster_uniport_protein(protein_name, organism, min_length, max_length, size, 
                                   fasta_file=None, cluster_dir=None, dna_fasta_file=None,
                                   req_id=None):
    # 如果没有指定文件，则使用query自动生成
    if fasta_file is None:
        query = f'({protein_name})'
        fasta_file = f'luciferase_sequences_{req_id}.fasta'
        sequences = search_uniprot_proteins(protein_name, organism, min_length, max_length, size)
        
        if not sequences:
            raise ValueError(f"No protein sequences found for '{protein_name}' with the specified criteria (Organism: {organism}, Length: {min_length}-{max_length}). Please try adjusting the synthesis parameters.")
        
        save_to_fasta(sequences, fasta_file)
        
    # 如果没有指定聚类输出目录，则自动生成
    if cluster_dir is None:
        cluster_dir = f'luciferase_cluster_output_{req_id}'
        os.makedirs(cluster_dir, exist_ok=True)
        
    # 聚类
    result_clstr_file = cluster_proteins(fasta_file, cluster_dir, c=0.9, T=10, n=5, req_id=req_id)
    
    # 如果没有指定DNA fasta文件，则自动生成
    if dna_fasta_file is None:
        dna_fasta_file = f'./reference_data/luciferase_dna_{req_id}.fasta'
    
    # 反向翻译
    protein_seq_reverse_translate(result_clstr_file, dna_fasta_file)
    
    return {
        'fasta_file': fasta_file,
        'cluster_dir': cluster_dir,
        'dna_fasta_file': dna_fasta_file
    }

def search_uniprot_proteins(query, organism=None, min_length=None, max_length=None, size=500):
    """
    Search UniProt for protein sequences based on a query.

    Args:
        query (str): The search query.
        organism (str, optional): The organism to filter by. Defaults to None.
        min_length (int, optional): The minimum sequence length. Defaults to None.
        max_length (int, optional): The maximum sequence length. Defaults to None.
        size (int, optional): The number of results to return. Defaults to 500.

    Returns:
        list: A list of dictionaries, where each dictionary contains the protein's ID and sequence.
    """
    base_url = "https://rest.uniprot.org/uniprotkb/search"
    
    # 构建查询
    # query_parts = [f"({query})"]

    # 1. 将输入的长查询字符串按空格拆分成关键词列表
    keywords = query.split()
    
    # 2. 为每个关键词构建一个查询部分，例如: (orsellinic) AND (acid) AND (synthase) ...
    #    这比匹配整个 "Orsellinic acid synthase ArmB" 字符串要灵活得多。
    keyword_queries = [f"({keyword})" for keyword in keywords]
    
    # 3. 将所有关键词查询用 AND 连接起来
    full_query_keywords = " AND ".join(keyword_queries)
    
    query_parts = [full_query_keywords] # 使用新的关键词查询
    if organism:
        # query_parts.append(f"(organism_id:{organism})")
        query_parts.append(f"(organism_name:{organism})")
    if min_length is not None and max_length is not None:
        query_parts.append(f"(length:[{min_length} TO {max_length}])")
    
    full_query = " AND ".join(query_parts)
    
    params = {
        "query": full_query,
        "fields": "accession,sequence",
        "format": "json",
        "size": size
    }
    
    try:
        response = requests.get(base_url, params=params)
        response.raise_for_status()  # Raise an exception for bad status codes
        data = response.json()
        
        sequences = []
        if "results" in data:
            for result in data["results"]:
                accession = result.get("primaryAccession")
                sequence = result.get("sequence", {}).get("value")
                if accession and sequence:
                    sequences.append({"id": accession, "sequence": sequence})
        
        return sequences
    
    except requests.exceptions.RequestException as e:
        print(f"Error fetching data from UniProt: {e}")
        return []

def cluster_proteins(input_fasta, output_dir, c=0.9, T=10, n=5, req_id=None):
    """
    Cluster protein sequences using CD-HIT.

    Args:
        input_fasta (str): Path to the input FASTA file.
        output_dir (str): Directory to save the clustered results.
        c (float, optional): Sequence identity threshold. Defaults to 0.9.
        T (int, optional): Number of threads. Defaults to 10.
        n (int, optional): Word size. Defaults to 5.

    Returns:
        str: Path to the representative sequences FASTA file.
    """
    output_prefix = os.path.join(output_dir, f"clustered_sequences_{req_id}")
    
    try:
        # Run CD-HIT
        # cd_hit(
        #     inp=input_fasta,
        #     out=output_prefix,
        #     c=c,
        #     T=T,
        #     n=n
        # )
        cd_hit(
            i=input_fasta,
            o=output_prefix,
            c=c,
            T=T,
            n=n
        )
        
        # Get the path to the representative sequences
        clstr_file = f"{output_prefix}.clstr"
        # The original read_clstr from pycdhit was unreliable. Using a manual parser instead.
        representative_ids = parse_clstr_manually(clstr_file)
        logging.info(f"Found {len(representative_ids)} representative IDs using manual parser.")
        
        # Extract representative sequences and save to a new FASTA file
        representative_fasta = f"{output_prefix}_representatives.fasta"
        
        with open(input_fasta, "r") as handle:
            sequences = {record.id: record for record in SeqIO.parse(handle, "fasta")}
        
        logging.info(f"Available sequence keys (sample): {list(sequences.keys())[:5]}")
        reps_written = 0
        with open(representative_fasta, "w") as out_handle:
            for rep_id in representative_ids:
                if rep_id in sequences:
                    SeqIO.write(sequences[rep_id], out_handle, "fasta")
                    reps_written += 1
                else:
                    logging.warning(f"Representative ID '{rep_id}' from clstr file not found in original fasta keys.")
        
        logging.info(f"Wrote {reps_written} representative sequences to {representative_fasta}.")
        return representative_fasta
    
    except Exception as e:
        # print(f"Error during clustering: {e}")
        # 打印异常类型和信息
        logging.error(f"Error during clustering: {type(e).__name__} - {e}")
        if isinstance(e, subprocess.CalledProcessError):
            logging.error(f"CD-HIT stdout:\n{e.stdout}")
            logging.error(f"CD-HIT stderr:\n{e.stderr}")
        # 打印完整的堆栈跟踪
        logging.error(traceback.format_exc()) 
        return None

def protein_seq_reverse_translate(input_faste, output_faste):
    """
    Reverse translate protein sequences from a FASTA file.

    Args:
        input_fasta (str): Path to the input protein FASTA file.
        output_fasta (str): Path to the output DNA FASTA file.
    """
    sequences_to_write = []
    
    # 确保输出目录存在
    output_dir = os.path.dirname(output_faste)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir)

    for record in SeqIO.parse(input_faste, "fasta"):
        protein_seq = str(record.seq)
        dna_seq = reverse_translate(protein_seq)
        
        # 创建新的序列记录
        dna_record = SeqRecord(
            Seq(dna_seq),
            id=record.id,
            description=record.description
        )
        sequences_to_write.append(dna_record)
        
    # 写入到输出文件
    with open(output_faste, "w") as handle:
        SeqIO.write(sequences_to_write, handle, "fasta")

def save_to_fasta(sequences, output_file):
    """
    Save a list of sequences to a FASTA file.

    Args:
        sequences (list): A list of dictionaries, where each dictionary has 'id' and 'sequence'.
        output_file (str): The path to the output FASTA file.
    """
    with open(output_file, 'w') as f:
        for seq_data in sequences:
            f.write(f">{seq_data['id']}\n")
            f.write(f"{seq_data['sequence']}\n")

def reverse_translate(protein_seq):
    """
    Reverse translate a protein sequence to a DNA sequence.
    This is a basic implementation and will use the most common codon for each amino acid.
    """
    # 大肠杆菌常用密码子表
    ecoli_codons = {
        'A': ['GCT', 'GCC', 'GCA', 'GCG'],
        'C': ['TGT', 'TGC'],
        'D': ['GAT', 'GAC'],
        'E': ['GAA', 'GAG'],
        'F': ['TTT', 'TTC'],
        'G': ['GGT', 'GGC', 'GGA', 'GGG'],
        'H': ['CAT', 'CAC'],
        'I': ['ATT', 'ATC', 'ATA'],
        'K': ['AAA', 'AAG'],
        'L': ['TTA', 'TTG', 'CTT', 'CTC', 'CTA', 'CTG'],
        'M': ['ATG'],
        'N': ['AAT', 'AAC'],
        'P': ['CCT', 'CCC', 'CCA', 'CCG'],
        'Q': ['CAA', 'CAG'],
        'R': ['CGT', 'CGC', 'CGA', 'CGG', 'AGA', 'AGG'],
        'S': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT', 'AGC'],
        'T': ['ACT', 'ACC', 'ACA', 'ACG'],
        'V': ['GTT', 'GTC', 'GTA', 'GTG'],
        'W': ['TGG'],
        'Y': ['TAT', 'TAC'],
        '*': ['TAA', 'TAG', 'TGA']  # 终止密码子
    }
    
    
    codon_map = {
        'A': 'GCT', 'C': 'TGC', 'D': 'GAC', 'E': 'GAA', 'F': 'TTC',
        'G': 'GGT', 'H': 'CAC', 'I': 'ATT', 'K': 'AAA', 'L': 'CTG',
        'M': 'ATG', 'N': 'AAC', 'P': 'CCT', 'Q': 'CAG', 'R': 'CGC',
        'S': 'TCC', 'T': 'ACC', 'V': 'GTG', 'W': 'TGG', 'Y': 'TAC',
        '*': 'TAA'  # Stop codon
    }
    
    dna_seq = ""
    for aa in protein_seq:
        if aa in codon_map:
            dna_seq += codon_map[aa]
        else:
            # Handle unknown amino acids, e.g., by adding 'NNN'
            # dna_seq += 'NNN'
            dna_seq += ecoli_codons.get(aa, ['NNN'])[0]
            
    return dna_seq

def add_plasmid_sequences(optimized_sequences: Dict[str, str], plasmid_start: str, plasmid_end: str, req_id: str) -> Tuple[Dict[str, str], str]:
    """
    Add plasmid start and end sequences to optimized DNA sequences.

    Args:
        optimized_sequences (Dict[str, str]): Dictionary with sequence IDs and their optimized DNA sequences.
        plasmid_start (str): The starting sequence of the plasmid.
        plasmid_end (str): The ending sequence of the plasmid.
        req_id (str): The request ID for generating unique filenames.

    Returns:
        Tuple[Dict[str, str], str]: A tuple containing:
            - Dictionary with sequence IDs and their final sequences including plasmid parts.
            - The path to the output FASTA file.
    """
    final_sequences = {}
    output_dir = f"./reference_data/protein_synthesis_data_{req_id}"
    os.makedirs(output_dir, exist_ok=True)
    output_file = os.path.join(output_dir, f"plasmid_sequences_{req_id}.fasta")

    with open(output_file, "w") as f:
        for seq_id, dna_seq in optimized_sequences.items():
            final_seq = f"{plasmid_start}{dna_seq}{plasmid_end}"
            final_sequences[seq_id] = final_seq
            f.write(f">{seq_id}\n{final_seq}\n")
            
    return final_sequences, output_file

def parse_clstr_manually(clstr_file: str) -> List[str]:
    """
    Manually parse a .clstr file from CD-HIT to extract representative sequence IDs.
    The representative sequence in a cluster is marked with a '*' at the end of the line.
    
    Args:
        clstr_file (str): Path to the .clstr file.

    Returns:
        List[str]: A list of representative sequence IDs.
    """
    representative_ids = []
    try:
        with open(clstr_file, 'r') as f:
            for line in f:
                # Representative line looks like: '0\t123nt, >A0A2V9P8C7... *'
                if '*' in line:
                    try:
                        # Extract the part after '>' and before '...'
                        seq_id = line.split('>')[1].split('...')[0]
                        representative_ids.append(seq_id)
                    except IndexError:
                        logging.warning(f"Could not parse representative line in clstr file: {line.strip()}")
    except FileNotFoundError:
        logging.error(f"Cluster file not found at {clstr_file}")
    
    return representative_ids

def run_primerize_pca(sequences_with_plasmid: Dict[str, str], req_id: str, output_dir: str) -> Dict[str, Any]:
    """
    Runs the Primerize PCA workflow on a set of sequences.

    Args:
        sequences_with_plasmid: A dictionary of sequence_id -> DNA sequence.
        req_id: A unique request ID.
        output_dir: The directory to save results.

    Returns:
        A dictionary containing the path to the result files.
    """
    os.makedirs(output_dir, exist_ok=True)
    results = {}
    
    # Primerize works on one sequence at a time.
    for seq_id, seq_data in sequences_with_plasmid.items():
        logging.info(f"Running Primerize for sequence: {seq_id}")
        try:
            # Assuming Primerize_1D is what we need for simple primer design around a sequence.
            # The usage from the docs seems to be what is needed.
            job_1d = primerize.Primerize_1D.design(
                seq_data, 
                MIN_TM=60.0, 
                NUM_PRIMERS=None, 
                MIN_LENGTH=15, 
                MAX_LENGTH=60, 
                prefix=f"{seq_id}_{req_id}"
            )

            if job_1d.is_success:
                result_path = os.path.join(output_dir, f"{seq_id}_primers")
                job_1d.save(path=result_path, name='Primer')
                # .save() creates a folder, inside which are xls and txt files.
                # Let's report the directory path.
                results[seq_id] = {'status': 'Success', 'path': result_path}
                logging.info(f"Primerize success for {seq_id}. Results saved to {result_path}")
            else:
                # Gracefully handle Primerize failure
                error_message = f"Primerize failed for sequence {seq_id}."
                try:
                    # Check if ERROR key exists before trying to access it
                    if 'ERROR' in job_1d.result:
                        error_details = job_1d.echo('ERROR')
                        error_message += f" Details: {error_details}"
                        logging.warning(error_message)
                        results[seq_id] = {'status': 'Failed', 'warnings': error_details}
                    else:
                        logging.warning(error_message + " No specific error details provided.")
                        results[seq_id] = {'status': 'Failed', 'warnings': 'Unknown failure'}
                except Exception as e:
                    # Fallback in case echo itself fails unexpectedly for other reasons
                    fallback_msg = f"Primerize failed for {seq_id} and failed to retrieve error details."
                    logging.error(fallback_msg, exc_info=True)
                    results[seq_id] = {'status': 'Error', 'error': 'Failed to retrieve failure reason'}

        except Exception as e:
            logging.error(f"An exception occurred while running Primerize for {seq_id}: {e}")
            logging.error(traceback.format_exc())
            results[seq_id] = {'status': 'Error', 'error': str(e)}

    return results 