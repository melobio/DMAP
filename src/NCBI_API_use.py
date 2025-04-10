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
from llm_utils.utils import get_llm_chat_completion
import json
# Set up your NCBI account information
# Entrez.email = "912837656@qq.com"
# Entrez.api_key = "24e5b06635f7b32dbd9b89c178a3caf3f009"
Entrez.email = "htang26186@gmail.com"
Entrez.api_key = "68d985ea43f2d14fe207179f9d1722720c08"
def retrieve_ncbi_ids(query_name, db_type="gene"):#, organism=""):
    """
    Retrieve gene or protein IDs from NCBI based on name
    :param query_name: Search term (such as gene name or protein name)
    :param db_type: Specify the database to search ("gene", "protein", or "species")
    :param organism: Optional species filter (e.g. "Homo sapiens")
    :return: List of IDs
    """
    logging.info('start retrieve')
    # 根据db_type选择正确的数据库
    if db_type == "gene":
        # 对于基因搜索，使用gene数据库
        search_db = "gene"
        fetch_db = "gene"
        # 使用Annotation作为判断标准
        validation_keyword = "Annotation:"
        # filter discontinued gene
        query_name = f"({query_name}) AND alive[prop]"
    else:
        # 对于蛋白质或物种搜索，使用nucleotide数据库
        search_db = "nucleotide"
        fetch_db = "nucleotide"
        
    logging.info(f"使用数据库: {search_db}，查询条件: {query_name}")
    handle = Entrez.esearch(db=search_db, term=query_name, sort="relevance")
    record = Entrez.read(handle)
    logging.info(record)
    ids = record["IdList"]
    handle.close()
    logging.info(f"查询到的ID: {ids}")
    
    # 筛选有效记录
    new_ids = []
    for id in ids:
        try:
            handle = Entrez.efetch(db=fetch_db, id=id, rettype="gb", retmode="text")
        except Exception as e:
            logging.info(f"ID {id} efetch 失败，跳过此ID")
            continue
        record_text = handle.read()
        handle.close()
        
        # 根据db_type使用不同的验证方法
        if db_type == "gene":
            # 对于基因，检查是否包含Annotation关键词
            if validation_keyword in record_text:
                logging.info(f"有效ID: {id}")
                new_ids.append(id)
        else:
            # 对于蛋白质或物种，使用多种方法检查序列类型
            try:
                # 1. 使用SeqIO解析GenBank格式，检查molecule_type注释
                record = SeqIO.read(StringIO(record_text), "genbank")
                
                # 查找molecule_type属性（可能存在于annotations字典中）
                logging.info(record.annotations)
                molecule_type = record.annotations.get("molecule_type", "")
                logging.info(f"ID {id} 序列类型: {molecule_type}")
                #exit()
                # 2. 如果annotations中没有molecule_type，尝试直接从LOCUS行解析
                if not molecule_type:
                    # 解析LOCUS行，例如: "LOCUS       AEVGFP                   922 bp    mRNA    linear   INV 30-DEC-1994"
                    locus_line = re.search(r'^LOCUS\s+\S+\s+\d+\s+bp\s+(\S+)', record_text, re.MULTILINE)
                    if locus_line:
                        molecule_type = locus_line.group(1).upper()
                
                logging.info(f"ID {id} 序列类型: {molecule_type}")
                
                # 3. 根据db_type决定要保留的序列类型
                if db_type == "protein" or db_type == "species":
                    # 当作为protein或species搜索时，检查是否为DNA序列
                    # #经确认，mRNA也符合要求
                    new_ids.append(id)
                else:
                    # 默认添加所有记录
                    new_ids.append(id)
                    
            except Exception as e:
                logging.info(f"解析ID {id}时出错: {str(e)}")
                # 如果解析失败但需要所有结果，可以选择保留ID
                # new_ids.append(id)
    
    logging.info(f"筛选后的有效ID数量: {len(new_ids)}")
    logging.info(f"筛选后的有效ID: {new_ids}")
    #exit()
    return new_ids


def parse_gene_info2(genbank_str, db_type="gene"):
    """
    解析GenBank字符串数据并提取指定字段
    
    :param genbank_str: GenBank格式的数据字符串
    :param db_type: 数据库类型，'gene'或'nucleotide'/'protein'/'species'
    :return: 包含提取字段的字典或None（解析失败时）
    """
    if db_type == "gene":
        # 原有的gene数据库解析逻辑
        gene_info = defaultdict(lambda: "N/A")  # 默认缺失值设为"N/A"
        qualifiers = defaultdict(dict)          # 存储不同特征类型的所有qualifiers
        
        try:
            record = SeqIO.read(StringIO(genbank_str), "genbank")
        except Exception as e:
            import traceback
            logging.error(f"解析失败：{e}\n内容：{genbank_str[:500]}")
            logging.error(f"解析失败：{traceback.format_exc()}")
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
                gene_info["OrgName_lineage"] = qual.get("db_xref", ["N/A"])[0].split(":")[1] if "db_xref" in qual and qual["db_xref"] else "N/A"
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
    
    else:
        # nucleotide/protein/species数据库解析逻辑
        nucleotide_info = {
            "Accession": "na",
            "Description": "na",
            "Length(bp)": "na",
            "Organism": "na",
            "DNA_sequence": "na",
            "Gene_name": "na",
            "Product": "na",
            "Protein_id": "na",
            "db_xref": "na",
            "References": "na"
        }

        try:
            # 使用SeqIO读取GenBank格式
            record = SeqIO.read(StringIO(genbank_str), "genbank")
            # print('****************record*****************', record)
            # print('*************************************')
            # 提取基本信息

            # 提取基本信息
            nucleotide_info["Accession"] = record.id
            nucleotide_info["Description"] = record.description
            nucleotide_info["Organism"] = record.annotations.get("organism", "na")

            # 提取序列长度
            if hasattr(record, 'seq') and isinstance(record.seq, Seq):
                nucleotide_info["Length(bp)"] = str(len(record.seq))
            else:
                nucleotide_info["Length(bp)"] = "na"

            # 提取DNA序列（前100字符加省略号）
            dna_sequence = "na"
            try:
                seq_str = str(record.seq)
                if len(seq_str) > 100:
                    dna_sequence = seq_str[:100] + "..."
                else:
                    dna_sequence = seq_str
            except:
                dna_sequence = "na"
            nucleotide_info["DNA_sequence"] = dna_sequence
            # 提取基因特征（处理可能的Attr/Key错误）
            gene_names = []
            product_names = []
            protein_ids = []
            db_xrefs = []
            # 获取features的安全方式
            features = getattr(record, 'features', [])
            for feature in features:
                qualifiers = feature.qualifiers if hasattr(feature, 'qualifiers') else {}
                if "gene" in qualifiers:
                    gene_names.extend(qualifiers.get("gene", []))
                if "product" in qualifiers:
                    product_names.extend(qualifiers.get("product", []))
                if "protein_id" in qualifiers:
                    protein_ids.extend(qualifiers.get("protein_id", []))
                if "db_xref" in qualifiers:
                    db_xrefs.extend(qualifiers.get("db_xref", []))
            # 统一处理特征字段（去重+取前两个）
            for key, values, field in zip(
                    ["Gene_name", "Product", "Protein_id", "db_xref"],
                    [gene_names, product_names, protein_ids, db_xrefs],
                    ["gene", "product", "protein_id", "db_xref"]
            ):
                if values:
                    # 去重保留顺序（使用dict.fromkeys）
                    unique_values = list(dict.fromkeys(values))
                    first_two = unique_values[:2]
                    nucleotide_info[key] = "|".join(first_two)
                else:
                    nucleotide_info[key] = "na"
            # 处理参考文献
            references = []
            for ref in record.annotations.get("references", []):
                this_ref = {
                    "title": getattr(ref, "title", "na"),
                    "authors": getattr(ref, "authors", "na"),
                    "journal": getattr(ref, "journal", "na")
                }
                references.append(this_ref)
            nucleotide_info["References"] = references if references else "na"
            return nucleotide_info

        except Exception as e:
            # 确保任何错误都返回初始化的"na"字典
            return nucleotide_info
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
            logging.info(f"GPT构造JSON错误，情况如下所示：\n{experiment_info_dict}")
            exit()
        return experiment_info_json_data
def parse_gene_info(genbank_str, db_type="gene"):
    """
    解析GenBank字符串数据并提取指定字段

    :param genbank_str: GenBank格式的数据字符串
    :param db_type: 数据库类型，'gene'或'nucleotide'/'protein'/'species'
    :return: 包含提取字段的字典或None（解析失败时）
    """
    if db_type == "gene":
        user_input = genbank_str
        logging.info(f'----user_input---: {user_input}')
        experiment_type_prompt = '''Given the genetic information stored in the string gb_str privided by user, extract the specified data fields and return the results as a Python dictionary.
        
        Fields to Extract (required_fields):
        Accession: Extract the value after "ID:" (e.g., 2064).
        Length(bp): Calculate the genomic length in base pairs using the chromosome coordinates in the Annotation field (e.g., 39728658 - 39688094 + 1).
        Description: Extract the full gene description from the "Name" field in the "Official Symbol" line (e.g., erb-b2 receptor tyrosine kinase 2 [Homo sapiens (human)]).
        Gene-track_geneid: Extract the MIM number (e.g., 164870).
        Gene-ref_locus: Extract the "Official Symbol" 
        Gene-ref_syn: Extract all entries from the "Other Aliases" field, separated by commas (e.g., CD340, HER-2, [...]).
        Org-ref_taxname: Extract the species name from the brackets in the "Name" field (e.g., Homo sapiens).
        Gene-ref_desc: Extract the gene description without the species bracket (e.g., erb-b2 receptor tyrosine kinase 2).
        Gene-commentary_text: Combine all entries from the "Other Designations" field, separated by semicolons (e.g., receptor tyrosine-protein kinase erbB-2; c-erb B2/neu protein; [...).
        OrgName_lineage: If present, extract the taxonomic lineage (e.g., "Homo sapiens, Primates, [...]"); mark as N/A if absent.
        Gene-commentary_accession: Use the same value as Accession.
        Seq-interval_from and Seq-interval_to: Extract the raw start and end coordinates from the Annotation field (e.g., 39688094 and 39728658).
        Strain: Mark as N/A (no strain information is provided in the input).
        Output Format:
        Return a JSON with all keys from required_fields, formatted as follows:
        {  
        "Accession": "...",  
        "Length(bp)": ...,  
        "Description": "...",  
        "Gene-track_geneid":"",
        "Gene-ref_locus":"",
        "Gene-ref_syn":"",
        "Org-ref_taxname":"..",
        "Gene-ref_desc":"..",
        "Gene-commentary_text":"..",
        "OrgName_lineage":"..",
        "Gene-commentary_accession":"..",
        "Seq-interval_from and Seq-interval_to":"..",
        "Strain":"...",
        }
        Notes:
        If a field is not explicitly present in the input string, use N/A.
        Ensure numerical values (e.g., Length(bp) or coordinates) are stored as integers or strings as appropriate.
        must return a JSON
        '''
        experiment_info_response = get_llm_chat_completion(
            messages=[
                {"role": "system", "content": experiment_type_prompt},
                {"role": "user", "content": user_input}
            ],
            response_format={"type": "json_object"},
        )
        gene_info = extract_json_response(experiment_info_response)
        logging.info(f'----gene_info---: {gene_info}')

        return gene_info

    else:
        # nucleotide/protein/species数据库解析逻辑
        nucleotide_info = {
            "Accession": "na",
            "Description": "na",
            "Length(bp)": "na",
            "Organism": "na",
            "DNA_sequence": "na",
            "Gene_name": "na",
            "Product": "na",
            "Protein_id": "na",
            "db_xref": "na",
            "References": "na"
        }

        try:
            # 使用SeqIO读取GenBank格式
            record = SeqIO.read(StringIO(genbank_str), "genbank")
            # print('****************record*****************', record)
            # print('*************************************')
            # 提取基本信息

            # 提取基本信息
            nucleotide_info["Accession"] = record.id
            nucleotide_info["Description"] = record.description
            nucleotide_info["Organism"] = record.annotations.get("organism", "na")

            # 提取序列长度
            if hasattr(record, 'seq') and isinstance(record.seq, Seq):
                nucleotide_info["Length(bp)"] = str(len(record.seq))
            else:
                nucleotide_info["Length(bp)"] = "na"

            # 提取DNA序列（前100字符加省略号）
            dna_sequence = "na"
            try:
                seq_str = str(record.seq)
                if len(seq_str) > 100:
                    dna_sequence = seq_str[:100] + "..."
                else:
                    dna_sequence = seq_str
            except:
                dna_sequence = "na"
            nucleotide_info["DNA_sequence"] = dna_sequence
            # 提取基因特征（处理可能的Attr/Key错误）
            gene_names = []
            product_names = []
            protein_ids = []
            db_xrefs = []
            # 获取features的安全方式
            features = getattr(record, 'features', [])
            for feature in features:
                qualifiers = feature.qualifiers if hasattr(feature, 'qualifiers') else {}
                if "gene" in qualifiers:
                    gene_names.extend(qualifiers.get("gene", []))
                if "product" in qualifiers:
                    product_names.extend(qualifiers.get("product", []))
                if "protein_id" in qualifiers:
                    protein_ids.extend(qualifiers.get("protein_id", []))
                if "db_xref" in qualifiers:
                    db_xrefs.extend(qualifiers.get("db_xref", []))
            # 统一处理特征字段（去重+取前两个）
            for key, values, field in zip(
                    ["Gene_name", "Product", "Protein_id", "db_xref"],
                    [gene_names, product_names, protein_ids, db_xrefs],
                    ["gene", "product", "protein_id", "db_xref"]
            ):
                if values:
                    # 去重保留顺序（使用dict.fromkeys）
                    unique_values = list(dict.fromkeys(values))
                    first_two = unique_values[:2]
                    nucleotide_info[key] = "|".join(first_two)
                else:
                    nucleotide_info[key] = "na"
            # 处理参考文献
            references = []
            for ref in record.annotations.get("references", []):
                this_ref = {
                    "title": getattr(ref, "title", "na"),
                    "authors": getattr(ref, "authors", "na"),
                    "journal": getattr(ref, "journal", "na")
                }
                references.append(this_ref)
            nucleotide_info["References"] = references if references else "na"
            return nucleotide_info

        except Exception as e:
            # 确保任何错误都返回初始化的"na"字典
            return nucleotide_info
        # nucleotide_info = {}
        #
        # try:
        #     # 使用SeqIO读取GenBank格式
        #     record = SeqIO.read(StringIO(genbank_str), "genbank")
        #
        #     # 提取基本信息
        #     nucleotide_info["Accession"] = record.id
        #     nucleotide_info["Description"] = record.description
        #     nucleotide_info["Length(bp)"] = len(record.seq)
        #     nucleotide_info["Organism"] = record.annotations.get("organism", "N/A")
        #
        #     # 提取部分DNA序列
        #     nucleotide_info["DNA_sequence"] = str(record.seq)#[:100] + "..." if len(record.seq) > 100 else str(record.seq)
        #
        #     # 提取特征信息
        #     gene_names = []
        #     product_names = []
        #     protein_ids = []
        #     db_xrefs = []
        #
        #     for feature in record.features:
        #         qual = feature.qualifiers
        #
        #         # 提取基因名
        #         if "gene" in qual:
        #             gene_names.append(qual["gene"][0])
        #
        #         # 提取产物名称
        #         if "product" in qual:
        #             product_names.append(qual["product"][0])
        #
        #         # 提取蛋白质ID
        #         if "protein_id" in qual:
        #             protein_ids.append(qual["protein_id"][0])
        #
        #         # 提取数据库交叉引用
        #         if "db_xref" in qual:
        #             db_xrefs.extend(qual["db_xref"])
        #
        #     # 去重并存储提取的特征
        #     nucleotide_info["Gene_name"] = "|".join(list(set(gene_names))[:2]) if gene_names else "N/A"
        #     nucleotide_info["Product"] = "|".join(list(set(product_names))[:2]) if product_names else "N/A"
        #     nucleotide_info["Protein_id"] = "|".join(list(set(protein_ids))[:2]) if protein_ids else "N/A"
        #     nucleotide_info["db_xref"] = "|".join(list(set(db_xrefs))[:2]) if db_xrefs else "N/A"
        #
        #     # 提取参考文献信息
        #     references = []
        #     for ref in record.annotations.get("references", []):
        #         ref_info = {
        #             "title": getattr(ref, "title", "N/A"),
        #             "authors": getattr(ref, "authors", "N/A"),
        #             "journal": getattr(ref, "journal", "N/A")
        #         }
        #         references.append(ref_info)
        #
        #     nucleotide_info["References"] = references if references else "N/A"
        #
        #     return nucleotide_info
        #
        # except Exception as e:
        #     logging.error(f"nucleotide解析失败：{e}\n内容：{genbank_str[:500]}")
        #     return None

    
def retrieve_gene_info(gene_id, rettype="gb", retmode="text", db_type="gene"):
    """
    Retrieve detailed gene records (GenBank format) using eFetch
    :param gene_id: NCBI gene ID (e.g.: 1017)
    :param rettype: Return data type (e.g.: "gb" for GenBank format, "xml" for XML format)
    :param retmode: Return format (default "text")
    :param db_type: Database type ("gene", "protein", "nucleotide", or "species")
    :return: Sequence record or raw data string
    """
    # 根据db_type选择正确的数据库
    if db_type == "gene":
        fetch_db = "gene"
        # rettype = "xml"
    else:
        fetch_db = "nucleotide"
    logging.info(f'----genbank_str---: {fetch_db}  {gene_id}  {rettype}  {retmode}')
    handle = Entrez.efetch(db=fetch_db, id=gene_id, rettype=rettype, retmode=retmode)
    # gene_info_str = handle.read()
    # if 'Error occurred' in gene_info_str:
    #     handle = Entrez.efetch(db="nucleotide", id=gene_id, rettype=rettype, retmode=retmode)
    return handle.read()

def get_gene_detailed_info(gene_id, output_file=None, db_type="gene"):
    """
    Get detailed gene information and save (optional)
    :param gene_id: NCBI gene ID
    :param output_file: Optional file path to save results as JSON or CSV
    :param db_type: Database type ("gene", "protein", "nucleotide", or "species")
    :return: Gene information dictionary
    """

    # 根据db_type选择正确的数据库进行查询
    if db_type == "gene":
        genbank_str = retrieve_gene_info(gene_id, rettype="gb", retmode="text", db_type=db_type)
        logging.info(f'----genbank_str---: {genbank_str}')
        try:
            gene_data = parse_gene_info(genbank_str, db_type=db_type)
        except Exception as e:
            logging.info(f"解析失败：改用protein数据库解析")
            genbank_str = retrieve_gene_info(gene_id, rettype="gb", retmode="text", db_type="nucleotide")
            gene_data = parse_gene_info(genbank_str, db_type="nucleotide")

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
        

    else:

        genbank_str = retrieve_gene_info(gene_id, rettype="gb", retmode="text", db_type=db_type)
        gene_data = parse_gene_info(genbank_str, db_type=db_type)
        logging.info(f'-------gene_data: {gene_data}')
        if gene_data is None:
            genbank_str = retrieve_gene_info(gene_id, rettype="gb", retmode="text", db_type="gene")
            gene_data = parse_gene_info(genbank_str, db_type="gene")
        return gene_data
    
def download_fasta_files(ids, output_dir, db_type="gene", details_list=[]):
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
    if (db_type == "species" or db_type == "protein"):
        logging.info(f"使用已解析的序列数据创建fna文件...")
        
        # 遍历details_list，找到匹配的ID
        for detail in details_list:
            if 'ncbi_id' in detail and detail['ncbi_id'] in ids:
                ncbi_id = detail['ncbi_id']
                
                logging.info(f'-------下载fasta文件: {ncbi_id}')
                matchake_file_str = os.path.join(output_dir,ncbi_id)
                logging.info(f'-------下载fasta文件: {matchake_file_str}')
                if not os.path.exists(matchake_file_str):
                    logging.info(f'-------下载fasta文件: {matchake_file_str} 不存在，创建目录')
                    os.system(f"mkdir {matchake_file_str}")

                # 创建ID文件夹
                id_dir = f"{matchake_file_str}/{ncbi_id}"
                if not os.path.exists(id_dir):
                    os.makedirs(id_dir)
                    
                # 创建ncbi_dataset/data文件夹结构以保持一致
                data_dir = f"{id_dir}/ncbi_dataset/data"
                if not os.path.exists(data_dir):
                    os.makedirs(data_dir)
                
                # 获取必要的信息
                accession = detail.get('Accession', 'unknown')
                organism = detail.get('Organism', 'unknown')
                gene_name = detail.get('Gene_name', 'unknown')
                description = detail.get('Description', 'unknown')
                sequence = detail.get('DNA_sequence', '')
                
                if not sequence:
                    logging.info(f"警告: ID {ncbi_id} 没有DNA序列数据，跳过")
                    continue
                
                # 创建FASTA格式序列文件
                fasta_path = f"{data_dir}/{accession}.fna"
                logging.info(f'-------下载fasta文件: {fasta_path}')
                # 构建FASTA标头行
                if gene_name != 'N/A' and gene_name != 'unknown':
                    header = f">{accession} {gene_name} [organism={organism}] {description}"
                else:
                    header = f">{accession} [organism={organism}] {description}"
                
                # 写入FASTA文件
                with open(fasta_path, "w") as fasta_file:
                    fasta_file.write(f"{header}\n")
                    
                    # 按每行60个碱基格式化序列
                    for i in range(0, len(sequence), 60):
                        fasta_file.write(f"{sequence[i:i+60]}\n")
                
                # 规范化生物学命名的文件名
                organism_safe = organism.replace(" ", "_")
                gene_name_safe = gene_name.replace(" ", "_")
                new_filename_path = f"{data_dir}/{organism_safe}_{gene_name_safe}_{accession}.fna"
                
                # 重命名文件
                os.rename(fasta_path, new_filename_path)
                fna_path_list.append(new_filename_path)
                logging.info(f"成功创建文件: {new_filename_path}")
        
        return fna_path_list
    elif db_type == "nucleotide":
        logging.info(f'-------nucleotide download start')
        for ncbi_id in ids:
            logging.info(f'-------nucleotide下载fasta文件: {ncbi_id}')
            matchake_file_str = f"{output_dir}/{ncbi_id}"
            gene_file_path = f"{matchake_file_str}/ncbi_dataset/data/{ncbi_id}.fna"
            logging.info(f'-------nucleotide下载fasta文件: {gene_file_path}')
            
            # 确保目录结构存在
            if not os.path.exists(matchake_file_str):
                os.makedirs(matchake_file_str)
            
            # 确保ncbi_dataset/data目录存在
            data_dir = f"{matchake_file_str}/ncbi_dataset/data"
            if not os.path.exists(data_dir):
                os.makedirs(data_dir)
                
            handle = Entrez.efetch(db="nucleotide", id=ncbi_id, rettype="fasta", retmode="text")
            gene_str = handle.read()
            # write gene_str to gene_file_path
            logging.info(f'-------nucleotide写入fasta文件: {gene_file_path} 覆盖写回原文件')
            with open(gene_file_path, "w") as output_handle:
                output_handle.write(gene_str)
            fna_path_list.append(gene_file_path)
        logging.info(f'-------nucleotide download end')
        return fna_path_list
    else:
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
                logging.info(f'-------下载fasta文件的command: {command}')
                try:
                    result = subprocess.run(command, check=True, capture_output=True, text=True)
                except subprocess.CalledProcessError as e:
                    logging.info(f"Error: {e}")
                    logging.info(f"Command Output: { e.stdout}")
                    logging.info(f"Command Error: {e.stderr}")
                logging.info(f"成功下载 {db_type} ID: {ncbi_id}")
                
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

        
    # 2. 下载FASTA文件
    try:
        download_fasta_files(
            ids=[ids[2]],
            output_dir=OUTPUT_DIR,
            db_type=SELECT_DB
        )
    except Exception as e:
        print(f"下载失败：\n{str(e)}")
        
    
    
    