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
from urllib.parse import quote
from llm_utils.utils import get_llm_chat_completion
import uuid
from pycdhit import cd_hit, read_clstr
os.environ["CD_HIT_DIR"] = "./cd-hit-v4.6.8-2017-1208"

# Set logging level
logging.basicConfig(format='%(levelname)s:%(message)s', level=logging.INFO)
# Disable debug logging for requests library
logging.getLogger('urllib3').setLevel(logging.WARNING)
logging.getLogger('requests').setLevel(logging.WARNING)

Entrez.email = "  "
Entrez.api_key = "  " 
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
        protein_mutation_dict["protein_name"] = experiment_info_json_data["protein_name"]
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
    
        stage+=1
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
        logging.info(f'Search results count: {len(data_list)}')
        
        if len(data_list) == 0:
            response = f'Sorry, the current search results for the protein {name} on uniprot are empty. You can manually upload the plasmid-modified gene file related to the protein {name} or adjust the name and search again.'
            return {"response": response, "operations":[{"title":"upload gene file", "options":[], "type":["file"], "key":"gene_path", "value":[]}], "stage": stage,
                     "search_type": "protein_mutation_type",
                    "data":{"protein_mutation_dict": protein_mutation_dict}, "state": 'continue'}

        else:

            response = f'I will provide the protein information related to {name}'
            return {"response": response, "operations":[{"title":"protein information","options":data_list[:60],"type":["single","input"],"key":"protein_select","value":[]}],
                    "stage": stage, "search_type": "protein_mutation_type",
                    "data":{"protein_mutation_dict": protein_mutation_dict}, "state": 'continue'}
    # user select proetin number --> gene sequence --> continue primer design
    elif stage == 3:
        stage+=1
        protein_mutation_dict = instruction['instruction']['data']['protein_mutation_dict']
        operation_temp = instruction['instruction']['operations'][0]['options']
        if 'protein_select' in instruction['instruction']:
        
            data_list = instruction['instruction']['protein_select'] # user select
            #gene_path = instruction['instruction']['gene_path']
            # user_select_protien_ncbi_download=""
            try:
                aa_dna_content, download_path = user_select_protein_ncbi_download(data_list)
            except Exception as e:
                raise Exception('File download failed')
            response = f"Protein gene selection has been completed as needed, the details are as follows: {aa_dna_content} "
            
            if download_path == []:
                return {"response": 'Sorry, the gene sequence corresponding to the protein you selected was not found.You can manually upload the plasmid-modified gene file or select other protein.',
                "operations":[{"title":"protein information","options":operation_temp,"type":["single","input"],"key":"protein_select","value":[]},{"title":"upload file", "options":[], "type":["file"], "key":"gene_path", "value":[]}],

                        "search_type": "protein_mutation_type", 
                        "data":{"protein_mutation_dict": protein_mutation_dict,"protein_gene_seq_path": ''},"stage": stage-2,
                        "state": 'continue'}
            else:
                response+=" In order to consider the full length of the gene sequence when designing primers, please click the upload button below to upload your plasmid-modified files, and keep the number of file uploads and file downloads equal."
                return {"response": response,
                "operations":[{"title":"upload file", "options":[], "type":["file"], "key":"gene_path", "value":[]}],
                        "search_type": "protein_mutation_type", "stage": stage,
                        "data":{"protein_mutation_dict": protein_mutation_dict,"protein_gene_seq_path": download_path}, "state": 'continue'}
                        
        elif 'gene_path' in instruction['instruction']:
        
            response = 'Sequence file retrieval completed'
            new_file_list = instruction['instruction']['gene_path']
            return {"response": response,  "operations":[],"stage": stage,
                "search_type": "protein_mutation_type",
                "data":{"protein_mutation_dict": protein_mutation_dict,"protein_gene_seq_path": new_file_list}, "state": 'stop'}
        
        
    elif stage == 4:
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
                    {"title":"start","options":[],"type":["input"],"key":"start_pos","value":[]},
                    {"title": "end","options": [],"type": ["input"],"key": "end_pos","value": []}
                ],"stage": stage,
                "search_type": "protein_mutation_type",
                "data":{"protein_mutation_dict": protein_mutation_dict,"protein_gene_seq_path": new_file_list,"max_length": seq_len},
                "state": 'continue'}
    else:
        response = 'The step of determining the DNA sequence is complete.'
        stage+=1
        new_file_list = instruction['instruction']['data']['protein_gene_seq_path']
        protein_mutation_dict = instruction['instruction']['data']['protein_mutation_dict']
        protein_mutation_dict['start_pos'] = instruction['instruction']['start_pos'][0]
        protein_mutation_dict['end_pos'] = instruction['instruction']['end_pos'][0]
        return {"response": response,  "operations":[],"stage": stage,
                "search_type": "protein_mutation_type",
                "data":{"protein_mutation_dict": protein_mutation_dict,"protein_gene_seq_path": new_file_list},
                "state": 'stop'}

# Protein secondary search: User specifies the protein, and NCBI downloads its reference gene sequence
def user_select_protein_ncbi_download(data_list):
    # print(human_decision)
    aa_dna_list = []
    for  idx in range(len(data_list)):
        pro_seq = data_list[idx]["Protein Sequence"]
        pro_id = data_list[idx]["Protein ID"]
        pro_name = data_list[idx]["Protein Name fasta"]
        for dna_id in data_list[idx]["DNA List"]:
            dna_seq, dna_define, dna_name = get_nucleotide_info(dna_id, pro_seq)
            if dna_seq != 'None':
                aa_dna_list.append((data_list[idx]["Protein Name"], data_list[idx]["Organism"], dna_name,
                                    dna_define, dna_seq, pro_id, pro_name, pro_seq))
                break

    # For frontend display and backend storage for primer design
    aa_dna_content = 'Based on your final choice, I give the following DNA sequence and amino acid sequence information:\n'
    download_path = []
    for idx, aa_dna_info in enumerate(aa_dna_list):
        # aa_dna_content += f"[{idx + 1}] {aa_dna_info[0]}protein({aa_dna_info[1]})：\n"
        # aa_dna_content += f"\>sp|{aa_dna_info[-3]}|{aa_dna_info[-2]}\n{aa_dna_info[-1]}\n\n"
        # aa_dna_content += f"\>{aa_dna_info[2]} {aa_dna_info[3]}\n{aa_dna_info[4]}\n\n"
        to_path = './src/reference_data/dna_file'
        ss = aa_dna_info[0].strip().replace(' ', '_').replace('(', '').replace(')', '').replace('/','')
        print('ss',ss)
        temp_path = os.path.join(to_path, ss+'.fasta')
        
        download_path.append(temp_path)
        with open(temp_path, 'w') as f:
            f.write(f">{aa_dna_info[2]} {aa_dna_info[3]}\n{aa_dna_info[4]}")
        f.close()

    return aa_dna_content, download_path
def user_select_protein_ncbi_download2(data_list,seq_list):
    # print(human_decision)
    aa_dna_list = []
    for  idx in range(len(data_list)):
        pro_seq =''
        pro_id = data_list[idx]["Protein ID"]
        for ii in range(len(seq_list)):
            if seq_list[ii]["Protein ID"] == pro_id:
                pro_seq = seq_list[ii]['Protein sequence'].rstrip('\n')
        logging.info(f'搜到的序列 {pro_seq}')
        pro_name = data_list[idx]["Protein Name fasta"]
        dna_id_list = ast.literal_eval(data_list[idx]["DNA List"])
        logging.info(f'------dna_id_list {dna_id_list}')
        for dna_id in dna_id_list:
            dna_seq, dna_define, dna_name = get_nucleotide_info(dna_id, pro_seq)
            if dna_seq != 'None':
                aa_dna_list.append((data_list[idx]["Protein Name"], data_list[idx]["Organism"], dna_name,
                                    dna_define, dna_seq, pro_id, pro_name, pro_seq))
                break

    # For frontend display and backend storage for primer design
    aa_dna_content = 'Based on your final choice, I give the following DNA sequence and amino acid sequence information:\n'
    download_path = []
    for idx, aa_dna_info in enumerate(aa_dna_list):
        # aa_dna_content += f"[{idx + 1}] {aa_dna_info[0]}protein({aa_dna_info[1]})：\n"
        # aa_dna_content += f"\>sp|{aa_dna_info[-3]}|{aa_dna_info[-2]}\n{aa_dna_info[-1]}\n\n"
        # aa_dna_content += f"\>{aa_dna_info[2]} {aa_dna_info[3]}\n{aa_dna_info[4]}\n\n"
        to_path = '/reference_data/dna_file'
        ss = aa_dna_info[0].strip().replace(' ', '_').replace('(', '').replace(')', '').replace('/','')
        print('ss',ss)
        temp_path = os.path.join(to_path, ss+'.fasta')
        download_path.append(temp_path)
        with open(temp_path, 'w') as f:
            f.write(f">{aa_dna_info[2]} {aa_dna_info[3]}\n{aa_dna_info[4]}")
        f.close()

    return aa_dna_content, download_path
def extract_json_response(response):
    # Extract JSON content from response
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


def get_nucleotide_info(name, aa_seq):
    # Search nucleotide database
    query = f"{name}"
    handle = Entrez.esearch(db="nucleotide", term=query, retmax=100000)
    record = Entrez.read(handle)
    handle.close()
    nucleotide_ids = record["IdList"]
    print('nucleotide_ids', nucleotide_ids)
    dna_seq = None
    dna_define = ""
    dna_name = ""
    # Based on the sequence and name provided by uniprot, extract the actual DNA sequence
    for nucleotide_id in nucleotide_ids:
        handle = Entrez.efetch(db="nucleotide", id=nucleotide_id, retmode="xml")
        records = Entrez.read(handle)
        handle.close()
        flag = False
        for record_info in records[0]["GBSeq_feature-table"]:
            if "CDS" == record_info["GBFeature_key"]:
                for quals in record_info["GBFeature_quals"]:
                    #if quals["GBQualifier_name"] == "translation":
                    print('quals type:',type(quals["GBQualifier_name"]))
                    print('check type:',type(quals["GBQualifier_name"]) == str)
                    # if type(quals["GBQualifier_name"]) == str:
                    if "GBQualifier_value" not in quals:
                        continue
                    pro_seq_d = quals["GBQualifier_value"]
                    if pro_seq_d == aa_seq:
                        loc_split = record_info["GBFeature_location"].split('(')[-1].split(')')[0].split(',')
                        if len(loc_split) == 1:
                            print('GBFeature_location', record_info["GBFeature_location"])
                            loc = [int(x.replace('<', '').replace('>', '')) - 1 for x in
                                   record_info["GBFeature_location"].split('(')[-1].split(')')[0].split('..')]
                            print(loc)
                            dna_seq = records[0]["GBSeq_sequence"][loc[0]:loc[1]]
                        else:
                            dna_seq = ''
                            print(loc_split)
                            loc = [x.split('..') for x in loc_split]
                            print(loc)
                            for loc_ in loc:
                                print(loc_)
                                dna_seq += records[0]["GBSeq_sequence"][int(loc_[0]):int(loc_[1])]
                        dna_define = records[0]["GBSeq_definition"]
                        dna_name = records[0]["GBSeq_accession-version"]
                        flag = True
                        break
                    else:
                        dna_define = 'None'
                        dna_seq = 'None'
                        dna_name = 'None'
                        flag = False

                if flag == True:
                    break
            else:
                dna_define = 'None'
                dna_seq = 'None'
                dna_name = 'None'
                flag = False

    return dna_seq, dna_define, dna_name

def search_uniprot_one(protein_name, Organism, Gene_Names, Entry_name=None, type=None):
    logging.info(f'-------搜索uniprot: {protein_name}, {Organism}, {Gene_Names}')
    if type:
        get_info_url = f"http://rest.uniprot.org/uniprotkb/search?query=%28id%3A{Entry_name}%29"
    else:
        if Organism ==None and Gene_Names == None:
            get_info_url = f"http://rest.uniprot.org/uniprotkb/search?query=%28protein_name%3A{protein_name}%29+AND+%28reviewed%3Atrue%29&format=json"
        elif Organism == None and protein_name == None:
            get_info_url = f"http://rest.uniprot.org/uniprotkb/search?query=%28gene%3A{Gene_Names}%29&format=json"
        elif Organism == None and Gene_Names != None:
            get_info_url = f"http://rest.uniprot.org/uniprotkb/search?query=%28protein_name%3A{protein_name}%29+AND+%28gene%3A{Gene_Names}%29&format=json"
        elif Organism!= None:
            get_info_url = f"http://rest.uniprot.org/uniprotkb/search?query=%28protein_name%3A{protein_name.replace(' ','%20')}%29+AND+%28organism_name%3A%22{Organism.replace(' ','%20')}%22%29&format=json"
    
    logging.info(f'-------搜索uniprot: {get_info_url}')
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
        
            
    logging.info(f"Extracted functional information: {data_list}")
    return search_info_list, data_list


def search_cluster_uniport_protein(protein_name, organism, min_length, max_length, size, 
                                   fasta_file=None, cluster_dir=None, dna_fasta_file=None,
                                   req_id=None):
    # 如果没有指定文件，则使用query自动生成
    if fasta_file is None:
        fasta_file = f"{protein_name}_sequences_{req_id}.fasta"
    if cluster_dir is None:
        cluster_dir = f"{protein_name}_cluster_output"
    if dna_fasta_file is None:
        dna_fasta_file = f"{protein_name}_sequences_dna_{req_id}.fasta"
    
    # 1. Retrieve protein sequences
    sequences = search_uniprot_proteins(protein_name, organism, min_length, max_length, size)
    print(f"共检索到 {len(sequences)} 条蛋白质序列")
    
    # 2. Save protein sequences as FASTA format
    save_to_fasta(sequences, fasta_file)

    # 3. Cluster protein sequences
    cluster_proteins(input_fasta=fasta_file, 
                     output_dir=cluster_dir, 
                     c=0.9, T=10, n=5, req_id=req_id)
    # 4. Reverse translate protein sequences to DNA sequences
    cluster_fasta = os.path.join(cluster_dir, f"cluster_result_{req_id}.fasta")
    os.makedirs(cluster_dir, exist_ok=True)
    protein_seq_reverse_translate(cluster_fasta, dna_fasta_file)
    
    return {
        'req_id': req_id,
        'fasta_file': fasta_file,
        'cluster_dir': cluster_dir,
        'dna_fasta_file': dna_fasta_file
    }


def search_uniprot_proteins(query, organism=None, min_length=None, max_length=None, size=500):
    """
    Search for protein sequences in UniProt database

    Args:
        query (str): Search keywords, can be protein name, gene name, etc.
        organism (str, optional): Organism name for filtering results
        min_length (int, optional): Minimum sequence length
        max_length (int, optional): Maximum sequence length

    Returns:
        list: List containing all matching sequence information
    """
    # Build search URL
    base_url = "https://rest.uniprot.org/uniprotkb/search"
    format = "json"

    # Build query conditions
    search_terms = [f"({query})"]
    if organism:
        search_terms.append(f"(organism_name:{organism})")
    if min_length is not None and max_length is not None:
        search_terms.append(f"(length:[{min_length} TO {max_length}])")

    # Combine query conditions
    query_string = " AND ".join(search_terms)

    all_results = []
    page = 1

    while True:
        # Build complete URL
        url = f"{base_url}?query={query_string}&format={format}&size={size}&page={page}"
        print("url:", url)
        try:
            # Send request
            response = requests.get(url)
            response.raise_for_status()

            # Parse response
            data = response.json()

            # If no results, exit loop
            if not data.get("results"):
                break

            # Process each result
            for result in data["results"]:
                sequence_info = {
                    "uniprot_id": result.get("primaryAccession", ""),
                    "protein_name": result.get("proteinDescription", {}).get("recommendedName", {}).get("fullName", {}).get("value", ""),
                    "organism": result.get("organism", {}).get("scientificName", ""),
                    "sequence": result.get("sequence", {}).get("value", ""),
                    "length": result.get("sequence", {}).get("length", 0),
                    "gene_names": [gene.get("geneName", {}).get("value", "") for gene in result.get("genes", [])],
                    "function": next((comment["texts"][0]["value"] for comment in result.get("comments", [])
                                      if comment.get("commentType") == "FUNCTION"), ""),
                    "subcellular_location": next((comment["texts"][0]["value"] for comment in result.get("comments", [])
                                                  if comment.get("commentType") == "SUBCELLULAR_LOCATION"), ""),
                    "tissue_specificity": next((comment["texts"][0]["value"] for comment in result.get("comments", [])
                                                if comment.get("commentType") == "TISSUE_SPECIFICITY"), "")
                }
                all_results.append(sequence_info)

            # If result count is less than requested, it's the last page
            if len(data["results"]) < size:
                break

            page += 1

        except requests.exceptions.RequestException as e:
            print(f"获取数据时出错: {e}")
            break

    return all_results


def cluster_proteins(input_fasta, output_dir, c=0.9, T=10, n=5, req_id=None):
    """
    Cluster protein sequences using cd-hit

    Args:
        input_fasta (str): Input fasta file path
        output_dir (str): Output directory
        c, T, n: cd-hit parameters
    Returns:
        DataFrame: Clustering results
    """
    os.makedirs(output_dir, exist_ok=True)
    out_fasta = os.path.join(output_dir, f"cluster_result_{req_id}.fasta")
    out_clstr = os.path.join(output_dir, f"cluster_result_{req_id}.clstr")
    res = cd_hit(
        i=input_fasta,
        o=out_fasta,
        c=c,
        T=T,
        n=n
    )
    # df_clstr = read_clstr(out_clstr)
    # df_clstr.to_csv(os.path.join(output_dir, "cluster_result.csv"), index=False)
    # print(df_clstr) 

def protein_seq_reverse_translate(input_faste, output_faste):
    """
    Reverse translate all protein sequences in FASTA file to DNA sequences and save as new FASTA file.

    Parameters:
        input_faste (str): Input protein FASTA file path
        output_faste (str): Output DNA sequence FASTA file path

    Description:
        This function reads protein sequences from FASTA file one by one, calls reverse_translate function to reverse translate them to DNA sequences,
        and writes them to output file in FASTA format. To prevent missing the last sequence, the last sequence is processed separately after the loop ends.
    """
    with open(input_faste, 'r') as fin, open(output_faste, 'w') as fout:
        seq_name = ""
        seq_lines = []
        for line in fin:
            line = line.strip()
            if line.startswith('>'):
                if seq_name and seq_lines:
                    protein_seq = ''.join(seq_lines)
                    dna_seq = reverse_translate(protein_seq)
                    fout.write(f"{seq_name}\n{dna_seq}\n")
                seq_name = line
                seq_lines = []
            else:
                seq_lines.append(line)
                
        # Process the last sequence
        if seq_name and seq_lines:
            protein_seq = ''.join(seq_lines)
            dna_seq = reverse_translate(protein_seq)
            fout.write(f"{seq_name}\n{dna_seq}\n")
                    

def save_to_fasta(sequences, output_file):
    """
    Save protein sequences as FASTA format

    Args:
        sequences (list): List containing sequence information, each element is a dict, needs to contain 'uniprot_id' and 'sequence'
        output_file (str): Output file path
    """
    with open(output_file, 'w', encoding='utf-8') as f:
        for seq in sequences:
            # Write sequence header
            # f.write(f">{seq['uniprot_id']} {seq['protein_name']}\n")
            f.write(f">{seq['uniprot_id']}\n")
            # Write sequence
            f.write(f"{seq['sequence']}\n\n")

def reverse_translate(protein_seq):
    """
    Reverse translate amino acid sequence to nucleotide sequence
    Using E. coli codon usage preferences
    """
    # E. coli common codon table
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
        '*': ['TAA', 'TAG', 'TGA']  # Stop codon
    }
    
    
    preferred_codons = {
        'A': 'GCC', 'C': 'TGC', 'D': 'GAC', 'E': 'GAA',
        'F': 'TTC', 'G': 'GGC', 'H': 'CAC', 'I': 'ATC',
        'K': 'AAA', 'L': 'CTG', 'M': 'ATG', 'N': 'AAC',
        'P': 'CCG', 'Q': 'CAG', 'R': 'CGC', 'S': 'AGC',
        'T': 'ACC', 'V': 'GTG', 'W': 'TGG', 'Y': 'TAC',
        '*': 'TAA'
    }
    
    dna_seq = ''
    for aa in protein_seq:
        if aa in preferred_codons:
            dna_seq += preferred_codons[aa]
        else:
            # 如果遇到未知氨基酸，使用第一个可用密码子
            dna_seq += ecoli_codons.get(aa, ['NNN'])[0]
    
    return dna_seq


if __name__ == "__main__":
    luciferase_sequences = search_uniprot_proteins(
        query="luciferase",
        organism="Escherichia coli",
        min_length=200,
        max_length=300
    )
   
    # 保存FASTA序列到文件
    # save_to_fasta(luciferase_sequences, "luciferase_sequences.fasta")
    # print(f"已保存 {len(luciferase_sequences)} 条序列到 luciferase_sequences.fasta")
    
    # cluster_proteins(input_fasta="luciferase_sequences.fasta", 
    #                  output_dir="cluster_output", 
    #                  c=0.9, T=10, n=5)
    
    # # 将蛋白质序列文件反向翻译为DNA序列文件
    # protein_seq_reverse_translate("./cluster_output/cluster_result.fasta", 
    #                         "./cluster_output/luciferase_sequences_dna.fasta")

    search_cluster_uniport_protein(query="luciferase", 
                                   organism="Escherichia coli", 
                                   min_length=200, max_length=300, size=500,  
                                   cluster_dir="test_data/cluster_output"
                                   )