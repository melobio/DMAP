from Bio import Entrez
import sys
from typing import List, Optional
import os
from Bio import SeqIO
import xml.etree.ElementTree as ET
import pandas as pd
from io import StringIO
import subprocess
import zipfile
from Bio.SeqFeature import SeqFeature
import logging
from collections import defaultdict
import re

# 设置您的NCBI账户信息
Entrez.email = "912837656@qq.com"
Entrez.api_key = "24e5b06635f7b32dbd9b89c178a3caf3f009"

def retrieve_ncbi_ids(query_name, db_type="gene"):#, organism=""):
    """
    Retrieve gene or protein IDs from NCBI based on name
    :param query_name: Search term (such as gene name or protein name)
    :param db_type: Specify the database to search ("gene" or "protein")
    :param organism: Optional species filter (e.g. "Homo sapiens")
    :return: List of IDs
    """
    # 确保db_type只能是"protein"或"gene"
    if db_type.lower() not in ["protein", "gene"]:
        logging.warning(f"不支持的数据库类型: {db_type}，将默认使用'gene'")
        db_type = "gene"
    
    handle = Entrez.esearch(db=db_type, term=query_name)
    record = Entrez.read(handle)
    ids = record["IdList"]
    handle.close()
    
    # Skip records without gene sequence data
    new_ids = []
    for id in ids:
        handle = Entrez.efetch(db="gene", id=id, rettype="gb",retmode="text")
        re = handle.read()
        if 'Annotation:' in re:
            print(id)
            new_ids.append(id)
    handle.close()
    
    return new_ids


def parse_gene_info(genbank_str):
    """解析GenBank字符串数据并提取指定字段"""
    gene_info = defaultdict(lambda: "N/A")  # 默认缺失值设为"N/A"
    qualifiers = defaultdict(dict)          # 存储不同特征类型的所有qualifiers
    
    try:
        record = SeqIO.read(StringIO(genbank_str), "genbank")
    except Exception as e:
        logging.error(f"解析失败：{e}\n内容：{genbank_str[:500]}")
        return None

    # **************** 基础信息 *********************
    gene_info["Accession"] = record.id                # Accession号
    gene_info["Description"] = record.description     # 基因描述
#     gene_info["Sequence"] = str(record.seq)           # 核酸序列
    gene_info["Length(bp)"] = len(record.seq)         # 长度
    gene_info["Org-ref_taxname"] = record.annotations.get("organism", "N/A")  # 种名

    # ************* 遍历解析所有序列特征 ************
    for feature in record.features:
        ft_type = feature.type.upper()
        qual = feature.qualifiers
        
        if ft_type == "SOURCE":  # 获取物种和分类层级
            gene_info["OrgName_lineage"] = qual.get("db_xref", ["N/A"])[0].split(":")[1]
            gene_info["Strain"] = qual.get("strain", ["N/A"])[0]
            
        elif ft_type == "GENE":  # 基因信息
            gene_info["Gene-ref_locus"] = qual.get("gene", ["N/A"])[0]
            gene_info["Gene-track_geneid"] = qual.get("gene_id", ["N/A"])[0]  # 可能为空
            
            synonyms = qual.get("gene_synonym", [])
            gene_info["Gene-ref_syn"] = "|".join(synonyms) if synonyms else "N/A"
            
            # 基因描述通常在gene或CDS的qualifiers中
            gene_info["Gene-ref_desc"] = qual.get("note", ["N/A"])[0]
            
        elif ft_type == "CDS":  # 蛋白质关联信息
            gene_info["ProteinID"] = qual.get("protein_id", ["N/A"])[0]
            gene_info["ProteinName"] = qual.get("product", ["N/A"])[0]
            
            # 提取序列区间
            gene_info["Seq-interval_from"] = feature.location.start
            gene_info["Seq-interval_to"] = feature.location.end
            
            # 提取对应accession
            gene_info["Gene-commentary_accession"] = qual.get("transcript_id", ["N/A"])[0]
            
        # 处理注释文本（如功能描述）
        if "note" in qual and qual["note"]:
            gene_info["Gene-commentary_text"] = qual["note"][0]
    
    # ************* 后处理标准化 ***************
    # 将区间转换为字符串（避免数字溢出CSV）
    gene_info["Seq-interval_from"] = str(gene_info["Seq-interval_from"])
    gene_info["Seq-interval_to"] = str(gene_info["Seq-interval_to"])
    
    # 确保所有目标字段都存在（填充缺失）
    required_fields = [
        "Gene-track_geneid", "Gene-ref_locus", "Gene-ref_syn", 
        "Org-ref_taxname", "Gene-ref_desc", "Gene-commentary_text", 
        "OrgName_lineage", "Gene-commentary_accession", 
        "Seq-interval_from", "Seq-interval_to", "Strain"
    ]
    for field in required_fields:
        if field not in gene_info:
            gene_info[field] = "N/A"
    
    return dict(gene_info)

    
def retrieve_gene_info(gene_id, rettype="gb", retmode="text"):
    """
    Retrieve detailed gene records (GenBank format) using eFetch
    :param gene_id: NCBI gene ID (e.g.: 1017)
    :param rettype: Return data type (e.g.: "gb" for GenBank format, "xml" for XML format)
    :param retmode: Return format (default "text")
    :return: Sequence record or raw data string
    """
    handle = Entrez.efetch(db="nucleotide", id=gene_id, rettype=rettype, retmode=retmode)
    return handle.read()

def get_gene_detailed_info(gene_id, output_file=None):
    """
    Get detailed gene information and save (optional)
    :param gene_id: NCBI gene ID
    :param output_file: Optional file path to save results as JSON or CSV
    :return: Gene information dictionary
    """
    try:
        genbank_str = retrieve_gene_info(gene_id)
        gene_data = parse_gene_info(genbank_str)
        logging.info(f'-------gene_data: {gene_data}')
        if output_file:
            _, ext = os.path.splitext(output_file)
            if ext == ".csv":
                pd.DataFrame([gene_data]).to_csv(output_file, index=False, encoding='utf-8-sig')
            elif ext == ".json":
                import json
                with open(output_file, 'w') as f:
                    json.dump(gene_data, f, indent=2)
            else:
                raise ValueError("仅支持CSV或JSON格式文件")
        
        return gene_data
        
    except Exception as e:
        import traceback
        logging.info(f"获取基因ID {gene_id} 信息失败：\n{str(e)}")
        logging.info(f"获取基因ID {gene_id} 信息失败：\n{traceback.format_exc()}")
        return None
    
def download_fasta_files(ids, output_dir, db_type="gene"):
    """
    Download FASTA files for genes or proteins using NCBI dataset tool
    :param ids: List of NCBI IDs
    :param output_dir: Output directory
    :param db_type: Database type ("gene" or "protein")
    """
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)
    fna_path_list = []
    logging.info(f'-------下载fasta文件: {ids}')
    for ncbi_id in ids:
        try:
            logging.info(f'-------下载fasta文件: {ncbi_id}')
            matchake_file_str = f"{output_dir}/{ncbi_id}"
            logging.info(f'-------下载fasta文件: {matchake_file_str}')
            if not os.path.exists(matchake_file_str):
                logging.info(f'-------下载fasta文件: {matchake_file_str} 不存在，创建目录')
                os.system(f"mkdir {matchake_file_str}")

            #output_path = f"{matchake_file_str}/{ncbi_id}/{ncbi_id}.zip"
            output_path = f'{matchake_file_str}/{ncbi_id}.zip'
            logging.info(f'-------下载fasta文件: {output_path}')
            command = [
                'datasets',
                'download',
                'gene',  # 指定数据库类型
                '--id' if db_type == 'protein' else ('gene-id'),  # 基因用gene-id，蛋白用id
                ncbi_id,
                '--include',
                'gene',
                '--filename',
                output_path
            ]
            print(command)
            result = subprocess.run(command, check=True, capture_output=True, text=True)
            print(f"成功下载 {db_type} ID: {ncbi_id}")
            
            #解压缩包到指定的"make file str"路径内        
            logging.info(f'-------下载fasta文件: {output_path} 解压缩')
            with zipfile.ZipFile(output_path, 'r') as zip_ref:
                zip_ref.extractall(matchake_file_str)

            gene_file_path = f"{matchake_file_str}/ncbi_dataset/data/gene.fna"
            logging.info(f'-------下载fasta文件: {gene_file_path}')

            records = list(SeqIO.parse(gene_file_path, "fasta"))
            first_record = records[0]
            # 覆盖写回原文件
            logging.info(f'-------下载fasta文件: {gene_file_path} 覆盖写回原文件')
            with open(gene_file_path, "w") as output_handle:
                SeqIO.write(first_record, output_handle, "fasta")

            record = next(SeqIO.parse(gene_file_path, "fasta"))
            # 提取header信息
            header = record.description

            # 正则提取基因名和GeneID、物种名
            gene_name_match = re.search(r"\s(\S+)\s\[", header)
            gene_id_match = re.search(r"\[GeneID=(\d+)\]", header)
            organism_match = re.search(r"\[organism=([^\]]+)\]", header)

            if gene_name_match and gene_id_match and organism_match:
                gene_name = gene_name_match.group(1)
                gene_id = gene_id_match.group(1)
                organism = organism_match.group(1).replace(" ", "_")

                new_filename_path = '/'.join(gene_file_path.split('/')[:-1])+'/'+f"{organism}_{gene_name}_GeneID_{gene_id}.fna"
                logging.info(f'-------下载fasta文件: {new_filename_path}')
                # 重命名文件
                os.rename(gene_file_path, new_filename_path)
                fna_path_list.append(new_filename_path)
                logging.info(f'-------下载fasta文件: {new_filename_path} 文件已重命名为')
            else:
                logging.info(f'-------下载fasta文件: 无法提取完整信息，请检查格式')


        except subprocess.CalledProcessError as e:
            import traceback
            logging.info(f"错误下载 {db_type} ID: {ncbi_id}\n{e.stderr}")
            logging.info(f"错误下载 {db_type} ID: {ncbi_id}\n{traceback.format_exc()}")
            return None, None

    return fna_path_list
        
if __name__ == "__main__":
    ##### 用户配置区 #####
    #QUERY_NAME = "(Aequorea victoria[Organism]) AND (Green Fluorescent Protein[Protein] OR gfp[Gene])"            # 检索的名称（基因名或蛋白名）
    QUERY_NAME = "Escherichia coli[Organism]"
    OUTPUT_DIR = "./"   # 输出目录
    #SELECT_DB = "protein"             # 指定检索类型："gene"或"protein"
    SELECT_DB = "gene"

    ##### 执行流程 #####
    # 1. 检索对应ID
    try:
        ids = retrieve_ncbi_ids(
            query_name=QUERY_NAME,
            db_type=SELECT_DB,
        )
        
        if not ids:
            raise ValueError(f"未找到符合条件的{SELECT_DB} ID！")

    except Exception as e:
        print(f"检索失败：\n{str(e)}")
        exit(1)
    print('检索到的gene id 为：',ids)
    details_list = []
    for id in ids:
         # 获取详细信息
        gene_details = get_gene_detailed_info(id, output_file= f"./tp53_{id}_info.csv")
        # 添加id字段到gene_details字典中
        
        print(f"{id}:", gene_details)
        if gene_details:
            gene_details['ncbi_id'] = id
            details_list.append(gene_details)
    print(details_list)
    #print(details_list)
    #exit()
#         if gene_details:
#             print("基因关键信息：")
#             print(f"Accession: {gene_details['Accession']}")
#             print(f"基因名称: {gene_details.get('GeneName', '未找到')}")
#             print(f"位置: {gene_details.get('Location', '未找到')}")
#             print(f"序列长度: {gene_details['Length(bp)']} bases")
#             print(f"蛋白质ID: {gene_details.get('ProteinID', '未找到')}")
#             print(f"描述: {gene_details['Description']}")
        
    # 2. 下载FASTA文件
    try:
        download_fasta_files(
            ids=[ids[2]],
            output_dir=OUTPUT_DIR,
            db_type=SELECT_DB
        )
    except Exception as e:
        print(f"下载失败：\n{str(e)}")
        
    
    
    