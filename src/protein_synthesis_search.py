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
def protein_mutation_search(instruction, stage):

    # protein name --> protein information
    if stage == 1:
        stage += 1
        
        protein_mutation_dict = {
            "Experiment_Direction": "protein mutation",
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
        experiment_info_json_data = extract_json_response(experiment_info_response)
        protein_mutation_dict["protein_name"] = experiment_info_json_data.get("protein_name", "")
        option_list = [
                {"title": 'Organism', "options": [], "type": ["single", "input"], "key":'Organism',
                 "value": [None]},
                {"title": 'Gene_name', "options": [], "type": ["single", "input"], "key": 'Gene_name',
                 "value": [None]},
                {"title": 'Protein_length', "options": [], "type": ["single", "input"], "key": 'Protein_length',
                 "value": [None]}]
        name = protein_mutation_dict["protein_name"]
        print('name:', protein_mutation_dict["protein_name"])
        response = f'In order to search more accurately, if you know the Organism, Gene Names, Length and other information related to the protein {name}, please provide it to us,If you do not know the relevant information, you can click submit directly and we will return the search results to you.'
        return {"response": response, "operations":option_list,
                "stage": stage, "search_type": "protein_mutation_type",
                "data":{"protein_mutation_dict": protein_mutation_dict},  "state": 'continue'}
    
    elif stage == 2:
        stage += 1
        protein_mutation_dict = instruction['instruction']['data']['protein_mutation_dict']
        name = protein_mutation_dict["protein_name"]

        protein_mutation_dict["Organism"] = instruction['instruction']["Organism"]
        protein_mutation_dict["Gene_Names"] = instruction['instruction']["Gene_name"]
        protein_mutation_dict["Length"] = instruction['instruction']["Protein_length"]
        logging.info(f'protein_mutation_dict：{protein_mutation_dict}')

        temp_O = protein_mutation_dict["Organism"][0]
        temp_n = protein_mutation_dict["Gene_Names"][0]
        temp_l = protein_mutation_dict["Length"][0]
        print('name:',name)
        
        protein_info, data_list = search_uniprot_one(name, temp_O, temp_n)
        logging.info(f'搜索结果数量 {len(data_list)}')
        
        if len(data_list) == 0:
            response = f'Sorry, the current search results for the protein {name} on uniprot are empty. You can manually upload the plasmid-modified gene file related to the protein {name} or adjust the name and search again.'
            return {"response": response, "operations":[{"title":"upload gene file", "options":[], "type":["file"], "key":"gene_path", "value":[]}], "stage": stage,
                     "search_type": "protein_mutation_type",
                    "data":{"protein_mutation_dict": protein_mutation_dict}, "state": 'continue'}

        else:
            # 保存搜索结果到字典中
            protein_mutation_dict["search_results"] = data_list
            
            # 补丁：如果 protein_name 在此阶段丢失，尝试从搜索结果中恢复
            if data_list and not protein_mutation_dict.get("protein_name"):
                first_result = data_list[0]
                # 假设 data_list 的每个元素都是一个包含 'Protein Name' 键的字典
                if 'Protein Name' in first_result and first_result['Protein Name']:
                    recovered_name = first_result['Protein Name']
                    protein_mutation_dict["protein_name"] = recovered_name
                    name = recovered_name # 更新局部变量以便在响应中使用

            response = f'I found {len(data_list)} protein sequences related to {name}. Please choose your workflow:'
            option_list = [
                {"title": "Protein Sequencing or Synthesis", "options": ["sequencing","synthesis"], "type": ["single","select"], "key": "workflow_type", "value": []},
            ]
            return {"response": response, "operations": option_list,
                    "stage": stage, "search_type": "protein_mutation_type",
                    "data":{"protein_mutation_dict": protein_mutation_dict}, "state": 'continue'}
    
    elif stage == 3:
        stage += 1
        protein_mutation_dict = instruction['instruction']['data']['protein_mutation_dict']

        # This branch is for when the user chose a workflow after a successful uniprot search
        if 'workflow_type' in instruction['instruction']:
            protein_mutation_dict["workflow_type"] = instruction['instruction']['workflow_type'][0]
            workflow_type = protein_mutation_dict["workflow_type"]
            
            if workflow_type == 'sequencing':
                # Ask user to select from the found proteins
                data_list = protein_mutation_dict.get("search_results", [])
                response = f"I found {len(data_list)} protein sequences. Please select the protein you want to sequence. You can also upload your own gene file if needed."
                option_list = [
                    {
                        "title": "Protein Information",
                        "options": data_list,
                        "type": ["multiple", "select"],
                        "key": "protein_select",
                        "value": []
                    },
                    {
                        "title":"Upload gene file", 
                        "options":[], 
                        "type":["file"], 
                        "key":"gene_path", 
                        "value":[]
                    }
                ]
                return {
                    "response": response,
                    "operations": option_list,
                    "stage": stage, 
                    "search_type": "protein_mutation_type",
                    "data": {"protein_mutation_dict": protein_mutation_dict},
                    "state": 'continue'
                }
            elif workflow_type == 'synthesis':
                # Ask user for synthesis parameters
                response = "Please provide the length range for the protein sequences to be used in synthesis."
                option_list = [
                    {"title": "Minimum Length", "options": [], "type": ["single", "input"], "key": "min_length", "value": ["0"]},
                    {"title": "Maximum Length", "options": [], "type": ["single", "input"], "key": "max_length", "value": ["1000"]}
                ]
                return {
                    "response": response,
                    "operations": option_list,
                    "stage": stage, # now stage is 4
                    "search_type": "protein_mutation_type",
                    "data": {"protein_mutation_dict": protein_mutation_dict},
                    "state": 'continue'
                }

        # # This branch is for when uniprot search was empty and user uploaded a file
        elif 'gene_path' in instruction['instruction']:
            # Assume this is for a sequencing workflow since the user provided a gene sequence
            protein_mutation_dict["workflow_type"] = "sequencing"
            
            # Use the absolute path provided by the instruction directly.
            # Previous attempts to make this path relative caused FileNotFoundError
            # because the script's working directory is not the project root.
            new_file_list = instruction['instruction']['gene_path']
            protein_mutation_dict['protein_gene_seq_path'] = new_file_list
            
            # This logic reads the file and asks for primer region
            seqs = ''
            with open(new_file_list[0],'r') as f:
                lines = f.readlines()
                for ll in lines:
                    if '>' in ll:
                        continue
                    seqs += ll.replace('\n','').strip()
            seq_len = len(seqs)
            response = f'The length of the gene sequence ranges from 1 to {seq_len}. Please further provide the target region for the designed primers, and we will design primers for this region.'
            
            return {"response": response,
                    "operations": [
                        {"title":"start","options":[],"type":["input"],"key":"start_pos","value":[]},
                        {"title": "end","options": [],"type": ["input"],"key": "end_pos","value": []}
                    ], 
                    "stage": stage, 
                    "search_type": "protein_mutation_type",
                    "data":{"protein_mutation_dict": protein_mutation_dict,"protein_gene_seq_path": new_file_list,"max_length": seq_len},
                    "state": 'continue'}
        
        # Fallback if no valid action is provided
        else:
            return {
                "response": "An unexpected error occurred at stage 3. Please select a workflow or upload a file.",
                "stage": 2, # Go back to stage 2 to make a choice
                "search_type": "protein_mutation_type",
                "data": instruction['instruction']['data'],
                "state": "continue"
            }

    # Stage 4: 处理两个工作流的第一步操作
    elif stage == 4:
        protein_mutation_dict = instruction['instruction']['data']['protein_mutation_dict']
        workflow_type = protein_mutation_dict.get("workflow_type")

        # 分支一：处理蛋白质测序流程的第一步 (选择蛋白质并下载DNA)
        if workflow_type == "sequencing":
            stage += 1
            # 获取在stage 3中呈现给用户的蛋白质选项，以便在失败时可以重新提供
            operation_temp = protein_mutation_dict.get("search_results", [])
            
            if 'protein_select' in instruction['instruction']:
                data_list = instruction['instruction']['protein_select']
                try:
                    aa_dna_content, download_path = user_select_protein_ncbi_download(data_list)
                except Exception as e:
                    logging.error(f"文件下载失败: {e}")
                    traceback.print_exc()
                    # 即使下载失败，也返回一个友好的错误提示而不是让整个程序崩溃
                    return {"response": f'An error occurred during file download: {e}. Please try again or upload the file manually.',
                            "operations":[{"title":"protein information","options":operation_temp,"type":["multiple","select"],"key":"protein_select","value":[]},{"title":"upload file", "options":[], "type":["file"], "key":"gene_path", "value":[]}],
                            "search_type": "protein_mutation_type", 
                            "data":{"protein_mutation_dict": protein_mutation_dict},
                            "stage": stage - 1, # 返回stage 3
                            "state": 'continue'}
                
                if download_path == []:
                    return {"response": 'Sorry, the gene sequence corresponding to the protein you selected was not found. You can manually upload the plasmid-modified gene file or select other protein.',
                            "operations":[{"title":"protein information","options":operation_temp,"type":["multiple","select"],"key":"protein_select","value":[]},{"title":"upload file", "options":[], "type":["file"], "key":"gene_path", "value":[]}],
                            "search_type": "protein_mutation_type", 
                            "data":{"protein_mutation_dict": protein_mutation_dict,"protein_gene_seq_path": ''},
                            "stage": stage - 1, # 返回stage 3
                            "state": 'continue'}
                else:
                    response = f"Protein gene selection has been completed. The details are as follows: {aa_dna_content}"
                    response += " In order to consider the full length of the gene sequence when designing primers, please click the upload button below to upload your plasmid-modified files, and keep the number of file uploads and file downloads equal."
                    return {"response": response,
                            "operations":[{"title":"upload file", "options":[], "type":["file"], "key":"gene_path", "value":[]}],
                            "search_type": "protein_mutation_type", "stage": stage,
                            "data":{"protein_mutation_dict": protein_mutation_dict,"protein_gene_seq_path": download_path}, "state": 'continue'}
            
            elif 'gene_path' in instruction['instruction']:
                # This part is for when the user uploaded a file directly in stage 3
                # The logic from the original stage 3 should be here.
                new_file_list = instruction['instruction']['gene_path']
                protein_mutation_dict['protein_gene_seq_path'] = new_file_list
                
                seqs = ''
                try:
                    with open(new_file_list[0],'r') as f:
                        lines = f.readlines()
                        for ll in lines:
                            if '>' in ll:
                                continue
                            seqs += ll.replace('\n','').strip()
                    seq_len = len(seqs)
                    response = f'The length of the gene sequence is {seq_len}. Please provide the target region for primer design.'
                    
                    return {"response": response,
                            "operations": [
                                {"title":"start","options":[],"type":["input"],"key":"start_pos","value":[]},
                                {"title": "end","options": [],"type": ["input"],"key": "end_pos","value": []}
                            ], 
                            "stage": stage, # Go to stage 5
                            "search_type": "protein_mutation_type",
                            "data":{"protein_mutation_dict": protein_mutation_dict,"protein_gene_seq_path": new_file_list,"max_length": seq_len},
                            "state": 'continue'}
                except FileNotFoundError:
                     return {
                        "response": f"Error: The file {new_file_list[0]} was not found. Please check the file path and try again.",
                        "stage": stage - 1, # Go back to stage 3
                        "search_type": "protein_mutation_type",
                        "data": {"protein_mutation_dict": protein_mutation_dict},
                        "state": 'continue'
                    }

        # 分支二：处理蛋白质合成流程的第一步 (聚类 + 密码子优化)
        elif workflow_type == "synthesis":
            stage += 1
            min_length = int(instruction['instruction'].get('min_length', [0])[0])
            logging.info(f'-------min_length: {min_length}')
            # 使用一个实际的大数代替无穷大
            max_length_str = instruction['instruction'].get('max_length', ['100000'])[0]
            max_length = int(max_length_str) if max_length_str and max_length_str.isdigit() else 100000
            logging.info(f'-------max_length: {max_length}')
            protein_name = protein_mutation_dict["protein_name"]
            logging.info(f'-------protein_name: {protein_name}')
            organism = protein_mutation_dict["Organism"][0]
            logging.info(f'-------organism: {organism}')
            req_id = str(uuid.uuid4())[:8]
            protein_mutation_dict["req_id"] = req_id
            logging.info(f'-------req_id: {req_id}')
            try:
                # 1. 搜索和聚类蛋白质序列
                cluster_result = search_cluster_uniport_protein(
                    protein_name=protein_name, organism=organism, min_length=min_length,
                    max_length=max_length, size=500, req_id=req_id
                )
                protein_mutation_dict['cluster_result'] = cluster_result
                logging.info(f'-------cluster_result: {cluster_result}')

                # 定义输出目录路径
                synthesis_output_dir = f"./reference_data/protein_synthesis_data_{req_id}"
                os.makedirs(synthesis_output_dir, exist_ok=True)

                # 2. 密码子优化
                optimized_sequences, excel_file = optimize_sequence(
                    fasta_file=cluster_result['dna_fasta_file'],
                    output_dir=synthesis_output_dir,
                    req_id=req_id
                )
                protein_mutation_dict['optimized_sequences'] = optimized_sequences
                protein_mutation_dict['optimized_excel'] = excel_file
                
                if not optimized_sequences:
                    error_message = (
                        "Codon optimization resulted in an empty set of sequences. "
                        "This may be because no sequences from the search results fell within the acceptable DNA length range for synthesis (150-4000 bp). "
                        "Please try adjusting the length parameters below and run the synthesis workflow again."
                    )
                    logging.error(error_message)
                    option_list = [
                        {"title": "Minimum Length", "options": [], "type": ["single", "input"], "key": "min_length", "value": ["0"]},
                        {"title": "Maximum Length", "options": [], "type": ["single", "input"], "key": "max_length", "value": ["1000"]}
                    ]
                    return {
                        "response": error_message,
                        "operations": option_list,
                        "stage": stage - 1, # 返回 stage 3
                        "search_type": "protein_mutation_type",
                        "data": {"protein_mutation_dict": protein_mutation_dict},
                        "state": 'continue'
                    }

                response = f"Successfully completed protein clustering and codon optimization for {protein_name}.\n"
                response += f"Generated files:\n- Clustered protein sequences: {cluster_result['cluster_dir']}\n"
                response += f"- Optimized DNA sequences (Excel): {excel_file}\n\n"
                response += f"Please provide the plasmid sequences to add to the optimized sequences:"
                
                option_list = [
                    {"title": "Plasmid Start Sequence", "options": [], "type": ["single", "input","text"], "key": "plasmid_start", "value": [""]},
                    {"title": "Plasmid End Sequence", "options": [], "type": ["single", "input","text"], "key": "plasmid_end", "value": [""]}
                ]
                
                return {"response": response, "operations": option_list, "stage": stage,
                        "search_type": "protein_mutation_type",
                        "data": {"protein_mutation_dict": protein_mutation_dict}, "state": 'continue'}
            
            except ValueError as e:
                logging.error(f"Error in protein synthesis step: {str(e)}")
                return {"response": str(e),
                        "stage": stage - 1, "search_type": "protein_mutation_type",
                        "data": {"protein_mutation_dict": protein_mutation_dict}, "state": 'continue'}
            except Exception as e:
                logging.error(f"Error in protein synthesis step: {str(e)}")
                logging.error(traceback.format_exc())
                return {"response": f"An unexpected error occurred during protein clustering or optimization: {str(e)}. Please try adjusting your parameters.",
                        "stage": stage - 1, "search_type": "protein_mutation_type",
                        "data": {"protein_mutation_dict": protein_mutation_dict}, "state": 'continue'}

    # Stage 5: 处理两个工作流的第二步操作
    elif stage == 5:
        protein_mutation_dict = instruction['instruction']['data']['protein_mutation_dict']
        workflow_type = protein_mutation_dict.get("workflow_type")

        # 分支一：蛋白质测序流程 - 处理上传文件并请求引物区域
        if workflow_type == "sequencing":
            stage += 1
            new_file_list = instruction['instruction']['gene_path']
            protein_mutation_dict = instruction['instruction']['data']['protein_mutation_dict']
            seqs = ''
            with open(new_file_list[0],'r') as f:
                lines = f.readlines()
                for ll in lines:
                    if '>' in ll:
                        continue
                    seqs += ll.replace('\n','').strip()
            seq_len = len(seqs)
            response = f'The length of the gene sequence ranges from 1 to {seq_len}. Please further provide the target region for the designed primers, and we will design primers for this region.'
            return {"response": response,
                    "operations": [
                        {"title":"start","options":[],"type":["input", "text"],"key":"start_pos_seq","value":[]},
                        {"title": "end","options": [],"type": ["input", "text"],"key": "end_pos_seq","value": []}
                    ], "stage": stage,
                    "search_type": "protein_mutation_type",
                    "data":{"protein_mutation_dict": protein_mutation_dict,"protein_gene_seq_path": new_file_list,"max_length": seq_len},
                    "state": 'continue'}
        
         # 分支二：蛋白质合成流程 - 添加质粒序列并运行OMEGA 
        elif workflow_type == "synthesis":
            stage += 1
            plasmid_start = instruction['instruction'].get('plasmid_start', [''])[0]
            plasmid_end = instruction['instruction'].get('plasmid_end', [''])[0]
            optimized_sequences = protein_mutation_dict['optimized_sequences']
            req_id = protein_mutation_dict["req_id"]
        
            try:
            # 添加质粒序列
                plasmid_sequences, plasmid_fasta_path = add_plasmid_sequences(
                    optimized_sequences=optimized_sequences, plasmid_start=plasmid_start,
                    plasmid_end=plasmid_end, req_id=req_id
                 )
            
                # 运行omega
                script_path = os.path.dirname(os.path.abspath(__file__))
                logging.info(f"Script path: {script_path}")

                # 定义数据和输出目录
                synthesis_data_dir = os.path.join("./reference_data/protein_synthesis_data", req_id)
                omega_output_dir = os.path.join(synthesis_data_dir, "omega_output")

                # 尝试多个可能的引物文件路径
                cwd = os.getcwd()
                logging.info(f"Current working directory: {cwd}")
                
                possible_primer_paths = [
                    os.path.join(cwd, '../omega/data/test_primers.csv'),  # Case 1: CWD is /app/src, so go up one level
                    os.path.join(cwd, 'omega/data/test_primers.csv'),  # Case 2: CWD is /app
                    './omega/data/test_primers.csv', # Relative from CWD
                    os.path.join(script_path, 'omega/data/test_primers.csv'),
                ]
                
                default_primers_path = None
                for path in possible_primer_paths:
                    abs_path = os.path.abspath(path)
                    logging.info(f"Checking primer path: {abs_path}")
                    if os.path.exists(abs_path):
                        default_primers_path = abs_path
                        logging.info(f"Found primers file at: {abs_path}")
                        break
                
                if default_primers_path is None:
                    raise FileNotFoundError(f"Could not find test_primers.csv in any of these locations: {[os.path.abspath(p) for p in possible_primer_paths]}")

                # 尝试多个可能的配置文件路径
                possible_config_paths = [
                    os.path.join(cwd, '../omega/configs/template.yml'),
                    os.path.join(cwd, 'omega/configs/template.yml'),
                    './omega/configs/template.yml',
                    os.path.join(script_path, 'omega/configs/template.yml'),
                ]
                
                config_path = None
                for path in possible_config_paths:
                    abs_path = os.path.abspath(path)
                    logging.info(f"Checking config path: {abs_path}")
                    if os.path.exists(abs_path):
                        config_path = abs_path
                        logging.info(f"Found config file at: {abs_path}")
                        break
                
                if config_path is None:
                    raise FileNotFoundError(f"Could not find template.yml in any of these locations: {[os.path.abspath(p) for p in possible_config_paths]}")

                omega_results = run_omega(
                    function_name='genes',
                    config_path=config_path,
                    req_id=req_id,
                    
                    # --- 使用动态路径和默认引物文件覆盖 YAML 中的设置 ---
                    input_seqs=plasmid_fasta_path,
                    primers=default_primers_path,
                    output_dir=omega_output_dir,
                    upstream_bbsite='AATG',
                    downstream_bbsite='TTAG'
                )
            
                protein_mutation_dict['plasmid_sequences'] = plasmid_sequences
                protein_mutation_dict['omega_results'] = omega_results
            
                response = f"Successfully completed protein synthesis workflow:\n- Added plasmid sequences: {plasmid_start} (start) and {plasmid_end} (end)\n"
                response += f"- Generated plasmid sequences file\n- Omega results: {omega_results}\n\nAll files have been generated successfully!"
            
                return {"response": response, "operations": [], "stage": stage,
                        "search_type": "protein_mutation_type",
                        "data": {"protein_mutation_dict": protein_mutation_dict}, "state": 'stop'}
            
            except Exception as e:
                logging.error(f"Error in plasmid addition or omega run: {str(e)}")
                logging.error(traceback.format_exc())  # Log the full traceback
                return {"response": f"Error during plasmid addition or omega run: {str(e)}. Please try again.",
                        "stage": 4, "search_type": "protein_mutation_type",
                        "data": {"protein_mutation_dict": protein_mutation_dict}, "state": 'continue'}

    # Stage 6: 最终步骤 (现在只处理测序流程的最后一步)
    elif stage == 6:
        stage += 1 
        protein_mutation_dict = instruction['instruction']['data']['protein_mutation_dict']
        workflow_type = protein_mutation_dict.get("workflow_type")

        # 仅处理蛋白质测序流程
        if workflow_type == "sequencing":
             protein_mutation_dict = instruction['instruction']['data']['protein_mutation_dict']
             
             start_pos_list = instruction['instruction'].get('start_pos_seq', [])
             end_pos_list = instruction['instruction'].get('end_pos_seq', [])

             # 检查用户是否输入了起止位置
             if not start_pos_list or not start_pos_list[0] or not end_pos_list or not end_pos_list[0]:
                 return {"response": "Start and end positions are required. Please provide the target region.",
                         "operations": [
                             {"title": "start", "options": [], "type": ["input", "text"], "key": "start_pos_seq", "value": []},
                             {"title": "end", "options": [], "type": ["input", "text"], "key": "end_pos_seq", "value": []}
                         ], "stage": 5,
                         "search_type": "protein_mutation_type",
                         "data":{"protein_mutation_dict": protein_mutation_dict,"protein_gene_seq_path": instruction['instruction']['data']['protein_gene_seq_path'],"max_length": instruction['instruction']['data']['max_length']},
                         "state": 'continue'}

             start_pos = int(start_pos_list[0])
             end_pos = int(end_pos_list[0])
             max_length = instruction['instruction']['data']['max_length']
             if start_pos < 1 or end_pos > max_length:
                 return {"response": "The starting position is out of range, please re-enter",
                         "operations": [
                             {"title": "start", "options": [], "type": ["input", "text"], "key": "start_pos_seq", "value": []},
                             {"title": "end", "options": [], "type": ["input", "text"], "key": "end_pos_seq", "value": []}
                         ], "stage": 5,
                         "search_type": "protein_mutation_type",
                         "data":{"protein_mutation_dict": protein_mutation_dict,"protein_gene_seq_path": instruction['instruction']['data']['protein_gene_seq_path'],"max_length": max_length},
                         "state": 'continue'}
             
             # 准备返回给前端的数据
             protein_mutation_dict['start_pos_seq'] = start_pos
             protein_mutation_dict['end_pos_seq'] = end_pos
             final_gene_path = instruction['instruction']['data']['protein_gene_seq_path']
             response = 'The target region for primer design has been determined. The process is complete.'
             
             return {"response": response, "operations":[], "stage": stage,
                     "search_type": "protein_mutation_type",
                     "data":{"protein_mutation_dict": protein_mutation_dict, "protein_gene_seq_path": final_gene_path},
                     "state": 'stop'}
        else:
            return {"response": f"Error: Synthesis workflow should have ended. Reached unexpected stage ({stage}).", 
                    "operations": [], "stage": stage, "search_type": "protein_mutation_type", "state": "stop"}
    
    else:
        # 捕获任何意外的阶段值
        return {"response": f"Error: Reached an unknown stage ({stage}). Please restart the process.", 
                "operations": [], "stage": stage, "search_type": "protein_mutation_type", "state": "stop"}


def user_select_protein_ncbi_download(data_list):
    # print(human_decision)

    aa_download_path = './reference_data/' + data_list[0]['Entry'] + '.fasta'
    dna_download_path = './reference_data/' + data_list[0]['Entry'] + '_dna.fasta'
    download_path = []
    aa_dna_content = []
    
    for temp in data_list:
        aa_download_path = './reference_data/' + temp['Entry'] + '.fasta'
        with Entrez.efetch(db="protein", id=temp['Entry'], rettype="fasta", retmode="text") as handle:
            content = handle.read()
            aa_dna_content.append({'aa_seq':content})
            with open(aa_download_path,'w') as f:
                f.write(content)

        dna_seq = get_nucleotide_info(temp['Entry'], content)
        if dna_seq != '':
            dna_download_path = './reference_data/' + temp['Entry'] + '_dna.fasta'
            with open(dna_download_path,'w') as f:
                f.write(f">{temp['Entry']}\n")
                f.write(dna_seq)
            download_path.append(dna_download_path)

            for i in range(len(aa_dna_content)):
                if temp['Entry'] in aa_dna_content[i]['aa_seq']:
                    aa_dna_content[i]['dna_seq'] = dna_seq
                    break
    
    return aa_dna_content, download_path

def user_select_protein_ncbi_download2(data_list,seq_list):
    # print(human_decision)

    aa_download_path = './reference_data/' + data_list[0]['Entry'] + '.fasta'
    dna_download_path = './reference_data/' + data_list[0]['Entry'] + '_dna.fasta'
    download_path = []
    aa_dna_content = []
    
    for temp in data_list:
        aa_download_path = './reference_data/' + temp['Entry'] + '.fasta'
        with Entrez.efetch(db="protein", id=temp['Entry'], rettype="fasta", retmode="text") as handle:
            content = handle.read()
            aa_dna_content.append({'aa_seq':content})
            with open(aa_download_path,'w') as f:
                f.write(content)

        # dna_seq = get_nucleotide_info(temp['Entry'], content)
        dna_seq = seq_list[0]
        if dna_seq != '':
            dna_download_path = './reference_data/' + temp['Entry'] + '_dna.fasta'
            with open(dna_download_path,'w') as f:
                f.write(f">{temp['Entry']}\n")
                f.write(dna_seq)
            download_path.append(dna_download_path)

            for i in range(len(aa_dna_content)):
                if temp['Entry'] in aa_dna_content[i]['aa_seq']:
                    aa_dna_content[i]['dna_seq'] = dna_seq
                    break
    
    return aa_dna_content, download_path


def extract_json_response(response):
    """
    从response中提取JSON内容
    """
    try:
        # 查找 "```json" 和 "```" 之间的内容
        match = re.search(r'```json\s*([\s\S]+?)\s*```', response)
        if match:
            json_str = match.group(1)
            return json.loads(json_str)
        else:
            return json.loads(response) # 尝试直接解析
    except Exception as e:
        print(f"Error parsing JSON from response: {e}")
        return {}


def get_nucleotide_info(name, aa_seq):
    # 搜索nucleotide数据库
    try:
        handle = Entrez.esearch(db="nuccore", term=f'"{name}"[Protein] AND "complete cds"[Properties]', retmax=1)
        record = Entrez.read(handle)
        handle.close() # 确保关闭句柄
        if record and record["IdList"]:
            protein_id = record["IdList"][0]
            # 获取nucleotide序列
            handle = Entrez.efetch(db="nuccore", id=protein_id, rettype="fasta", retmode="text")
            nucleotide_record = SeqIO.read(handle, "fasta")
            handle.close() # 确保关闭句柄
            dna_seq = str(nucleotide_record.seq)
            return dna_seq
        else:
            return ""
    except Exception as e:
        logging.error(f"Error fetching nucleotide sequence: {str(e)}")
        return ""

def search_uniprot_one(protein_name,Organism,Gene_Names,Entry_name=None, type=None):
    logging.info(f'-------搜索uniprot: {protein_name}, {Organism}, {Gene_Names}')
    if type:
        get_info_url = f"http://rest.uniprot.org/uniprotkb/search?query=%28id%3A{Entry_name}%29"
    else:
        query_parts = []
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


# def search_uniprot_one(protein_name, Organism, Gene_Names, Entry_name=None, type=None):
#     protein_info = []
#     protein_list = []
#     query = f'{protein_name}'
#     if Organism != '' and Organism != None:
#         query = query + f' AND (organism_name:{Organism})'
#     if Gene_Names != '' and Gene_Names != None:
#         query = query + f' AND (gene:{Gene_Names})'

#     query = quote(query)

#     url = f"https://rest.uniprot.org/uniprotkb/search?query={query}&fields=id,protein_name,gene_names,organism_name,length,sequence&format=json&size=500"
#     logging.info(f' url：{ url}')
    
#     # print(url)
#     try:
#         response = requests.get(url)
#         response.raise_for_status()
#         data = response.json()
        
#         if 'results' in data:
#             results = data['results']
#             print('length of results:', len(results))
#             for result in results:
#                 entry = result.get('primaryAccession')
#                 protein_name = result['proteinDescription']['recommendedName'].get('fullName', {}).get('value', 'N/A')
#                 gene_names_list = result.get('genes', [])
#                 if gene_names_list:
#                     gene_names = ', '.join([gene.get('geneName', {}).get('value', 'N/A') for gene in gene_names_list])
#                 else:
#                     gene_names = 'N/A'
#                 organism = result['organism'].get('scientificName', 'N/A')
#                 length = result['sequence'].get('length', 'N/A')
#                 sequence = result['sequence'].get('value', '')
                
#                 protein_info.append(
#                     {
#                         "Entry": entry,
#                         "Protein names": protein_name,
#                         "Gene names": gene_names,
#                         "Organism": organism,
#                         "Length": str(length),
#                         "Sequence": sequence,
#                     }
#                 )
                
#                 protein_list.append(
#                     {
#                         "title": "Protein names: " + protein_name + "Gene names: " + gene_names + "Organism: " + organism,
#                         "options": [], "type": ["protein_info"], "key": "sequence",
#                         "value": {"Entry": entry, "Protein names": protein_name, "Gene names": gene_names,
#                                   "Organism": organism, "Length": str(length)}
#                     }
#                 )
#         return protein_info, protein_list
#     except requests.exceptions.RequestException as e:
#         print(f"An error occurred: {e}")
#         return [],[]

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

    # ---------> 新的、更智能的查询构建 <---------
    # 1. 将输入的长查询字符串按空格拆分成关键词列表
    keywords = query.split()
    
    # 2. 为每个关键词构建一个查询部分，例如: (orsellinic) AND (acid) AND (synthase) ...
    #    这比匹配整个 "Orsellinic acid synthase ArmB" 字符串要灵活得多。
    keyword_queries = [f"({keyword})" for keyword in keywords]
    
    # 3. 将所有关键词查询用 AND 连接起来
    full_query_keywords = " AND ".join(keyword_queries)
    
    query_parts = [full_query_keywords] # 使用新的关键词查询
    # ----------------------------------------------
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
            dna_seq += 'NNN'
            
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