
import pandas as pd
import openai
import os
import json
import re
from llm_utils.utils import get_llm_chat_completion
# whole_genome search tool
def whole_genome_search(instruction, stage):
    # description genetic disorder search tool
    whole_genome_test_system_prompt = """. 
    """
    if stage == 1:
        #使用LLM提取病毒名称
        experiment_type_prompt = """Based on the user's contextual dialogue, you need to perform information extraction. The information to be extracted includes:  
        1.virus_name (virus name,Return null if no virus was mentioned in the user conversation)   
        The results should be returned to me in JSON format.  
        Example is shown below:
        '''json
        {  
          "virus_name": 'Severe acute respiratory syndrome coronavirus 2',   
        }
        '''
        """
        conversation = instruction['conversation']
        conversation_str = "\n\n".join([i["role"] + ':\n' + i['content'] for i in conversation][-2:])
        print('**********************conversation_str',conversation_str)
        experiment_info_response = get_llm_chat_completion(
            messages=[
                {"role": "system", "content": experiment_type_prompt},
                {"role": "user", "content": conversation_str}
            ],
            response_format={"type": "json_object"},
        )
        disease_json_data = extract_json_response(experiment_info_response)
        virus_name = disease_json_data['virus_name']
        print('**************disease_name***********',virus_name)

        response = f'I will provide the sequenece of the {virus_name}'
        stage += 1
        # OMIM dataset
        info_data = get_virus_info(virus_name)
        return {"response": response,"operations":[{"title":"virus information","options":info_data,"type":["single","input"],"key":"gene_select","value":[]}], "stage": stage,
                "search_type": "whole_genome_type","search_system_prompt": whole_genome_test_system_prompt,
                "state": 'continue'}
    # user select --> gene name list --> gene sequence and snp
    elif stage == 2:
        stage += 1
        response = f'The step of determining the DNA sequence is complete.'
        
        target_gene_names_list = instruction['instruction']['gene_select']
        #根据用户选择的信息，下载对应的fasta序列


        result = []
        len_list =[]
        # 打开文件并读入内容
        with open(fasta_file, 'r') as file:
            file_content = file.read().splitlines()
            file.close()
        for ii in range(len(gene_names)):
            na = gene_names[ii]
            temp_seq = get_dna_seq(chr_list[ii][3:], start_list[ii], end_list[ii], file_content)
            len_list.append(len(temp_seq))
            temp_path = os.path.join(dna_file_path, f'{na}.fasta')
            with open(temp_path, 'w') as f:
                f.write(f'>{na}\n')
                f.write(temp_seq)
                f.close()
            result.append(temp_path)
        response = f'You have already determined the name of the gene {target_gene_names_list} related to the current genetic disease. Do you need to search for other genetic disease related information? If so, please provide the name of the disease. If not, we will proceed to the next stage of the primer design process.'
        return {"response": response,
                "data":{"target_gene_list": target_gene_names_list},
                "search_type": 'whole_genome_type',
                "search_system_prompt": whole_genome_test_system_prompt, "stage": stage,"state": 'continue'}

def get_dna_seq(chr_num, start, end,file_content):
    chr_name = f'chromosome {chr_num}'
    # fasta文件中的染色体名称
    all_chr_name = 'Homo sapiens ' + chr_name + ', GRCh38.p14 Primary Assembly'
    print(all_chr_name)
    # 用于存储提取的内容
    extracted_content = ""
    # 是否找到了chr
    found_chr = False
    # 在内存中搜索包含"all_chr_name"的行并提取内容
    for i, line in enumerate(file_content):
        if not found_chr and all_chr_name in line:
            found_chr = True
        elif found_chr:
            if line.startswith('>'):
                # 如果是新的标题行，则停止提取
                break
            extracted_content += line
    temp_seq = extracted_content[int(start):int(end)].upper()
    return temp_seq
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

def get_disease_gene(disease_name):
    path = '/reference_data/pheno2gene.csv'
    gene_df = pd.read_csv(path)
    if disease_name is None:
        return "disease_name 不能为 None"
    if '"' in disease_name:
        disease_name = disease_name.replace('"', "'")

    disease_gene_list = []
    gene_list = list(gene_df['HGNC'])
    phenotype_list = list(gene_df['Phenotype'])
    for ii in range(len(gene_list)):
        disease_genedict = {}
        if disease_name.lower() in phenotype_list[ii].lower():
            temp = phenotype_list[ii].replace('?', '').replace(':', '').replace('{', '').replace('}', '')
            disease_genedict['disease'] = temp
            disease_genedict['gene'] = gene_list[ii]
            disease_gene_list.append(disease_genedict)
    print('disease_gene_list',disease_gene_list)
    if len(disease_gene_list) == 0:
        return f'sorry, No causative gene related to {disease_name} has been found,You can select other genetic diseases for analysis.'
    else:
        return disease_gene_list
