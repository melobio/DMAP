# -*- coding: utf-8 -*-
import primerize
import os
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import re
import csv
import inspect

import yaml
from typing import Optional, Union, Tuple, Dict

from omega.code.omega import genes, junctions
from omega.code.data_classes import Enzyme, EnzymeTypes, LigationDataOpt

import pandas as pd


def extract_primers_to_csv(txt_file, output_csv):
    """
    从primerize生成的txt文件中提取引物序列，并保存为CSV格式。
    
    参数:
        txt_file (str): primerize生成的txt文件路径
        output_csv (str): 输出的CSV文件路径
    """
    try:
        # 读取txt文件
        with open(txt_file, 'r') as f:
            content = f.read()
        
        # 提取START和END之间的内容
        pattern = r'------/\* START \*/------\n(.*?)\n------/\* END \*/------'
        match = re.search(pattern, content, re.DOTALL)
        
        if not match:
            raise ValueError("未找到引物序列")
            
        primers_text = match.group(1)
        
        # 解析引物信息
        primers = []
        for line in primers_text.strip().split('\n'):
            # 分割每行，格式为：name sequence 25nm STD
            parts = line.strip().split('\t')
            if len(parts) >= 2:
                primer_name = parts[0]
                primer_sequence = parts[1]
                # 从name中提取gene_id（例如从A0A2X1NEY1-1F中提取A0A2X1NEY1）
                gene_id = primer_name.split('-')[0]
                primers.append([gene_id, primer_name, primer_sequence])
        
        # 写入CSV文件
        with open(output_csv, 'w', newline='') as f:
            writer = csv.writer(f)
            writer.writerow(['Gene ID', 'Primer Name', 'Primer Sequence'])
            writer.writerows(primers)
            
        return True, f"成功提取引物序列并保存到 {output_csv}"
        
    except Exception as e:
        return False, f"提取引物序列时出错: {str(e)}"

def process_all_txt_files(input_folder="./primer_design_txt", output_folder="./primer_design_csv"):
    """
    处理指定文件夹下所有的txt文件，为每个txt文件生成对应的csv文件。
    
    参数:
        input_folder (str): 包含txt文件的文件夹路径
        output_folder (str): 保存csv文件的文件夹路径
    """
    try:
        # 确保输入文件夹存在
        if not os.path.exists(input_folder):
            raise ValueError(f"文件夹 {input_folder} 不存在")
            
        # 确保输出文件夹存在
        if not os.path.exists(output_folder):
            os.makedirs(output_folder)
            
        # 获取所有txt文件
        txt_files = [f for f in os.listdir(input_folder) if f.endswith('.txt')]
        
        if not txt_files:
            return False, f"在 {input_folder} 中没有找到txt文件"
            
        results = []
        for txt_file in txt_files:
            # 构建完整的文件路径
            txt_path = os.path.join(input_folder, txt_file)
            # 构建对应的csv文件路径（将.txt替换为.csv）
            csv_file = txt_file.replace('.txt', '.csv')
            csv_path = os.path.join(output_folder, csv_file)
            
            # 处理每个txt文件
            success, message = extract_primers_to_csv(txt_path, csv_path)
            results.append(f"{txt_file}: {message}")
            
        return True, "\n".join(results)
        
    except Exception as e:
        return False, f"处理文件时出错: {str(e)}"

def removeATG(x):
    if x.startswith('ATG'):
        return x[3:]
    else:
        return x

def oligo_primerize(fasta_file, min_tm=60.0, num_primers=None, min_length=15, max_length=60, 
                  output_folder="./primer_design_txt"):
    """
    设计引物并保存结果到指定文件夹。

    参数:
        fasta_file (str): FASTA文件路径
        min_tm (float): 最小熔解温度，默认60.0
        num_primers (int): 引物数量，默认None
        min_length (int): 最小引物长度，默认15
        max_length (int): 最大引物长度，默认60
        output_folder (str): 输出文件夹路径，默认'./primer_design_result'

    返回:
        tuple: (bool, str) - (是否成功, 结果信息或错误信息)
    """
    try:
        # 确保目标文件夹存在
        if not os.path.exists(output_folder):
            os.makedirs(output_folder)

        # 读取FASTA文件中的所有序列
        sequences = {}
        with open(fasta_file, 'r') as handle:
            for record in SeqIO.parse(handle, "fasta"):
                sequences[record.id] = str(record.seq)

        results = []
        for seq_id, sequence in sequences.items():
            gen_id = seq_id.split('|')[1]
            prm_1d = primerize.Primerize_1D
            job_1d = prm_1d.design(sequence,
                                  MIN_TM=min_tm,
                                  NUM_PRIMERS=num_primers,
                                  MIN_LENGTH=min_length,
                                  MAX_LENGTH=max_length,
                                  prefix=f"{gen_id}")

            if job_1d.is_success:
                # print(job_1d)
                # 保存到指定文件夹
                job_1d.save(output_folder)
                results.append(f"Results saved to {output_folder}")
            else:
                results.append(f"Unsuccessful for sequence {gen_id}")

        return True, "\n".join(results)

    except Exception as e:
        return False, f"Error occurred: {str(e)}"


def run_omega(function_name, config_path="configs/genes_test.yml", 
              req_id=None, **kwargs):
    """
    运行OMEGA程序
    
    参数:
        function_name: str, 要运行的函数名 ('genes' 或 'junctions')
        config_path: str, 配置文件路径，默认为 configs/genes_test.yml
        **kwargs: 动态参数，用于覆盖配置文件中的值
    
    返回:
        dict: 包含输出文件路径的字典
    """
    # if req_id:
    #     output_dir = f"omega_output_{req_id}"
    # else:
    #     output_dir = "omega_output"
    
    # 读取配置文件
    with open(config_path, 'r') as f:
        config = yaml.safe_load(f)

    # 使用传入的kwargs更新配置
    config.update(kwargs)

    # 确保输出目录存在
    output_dir = config.get('output_dir', 'output')
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    # 根据function_name选择要运行的函数
    if function_name == 'genes':
        # 智能地过滤config，只传递genes函数接受的参数
        valid_params = inspect.signature(genes).parameters.keys()
        filtered_config = {k: v for k, v in config.items() if k in valid_params}
        genes(**filtered_config)
    elif function_name == 'junctions':
        # 为junctions也进行同样的操作，以增加稳健性
        valid_params = inspect.signature(junctions).parameters.keys()
        filtered_config = {k: v for k, v in config.items() if k in valid_params}
        junctions(**filtered_config)
    else:
        raise ValueError(f"不支持的函数名: {function_name}，只支持'genes'或'junctions'")
    
    # 返回输出文件路径
    # output_dir = config.get('output_dir', 'output')
    final_output_dir = config.get('output_dir', 'output')
    return {
        'oligo_order': f"{final_output_dir}/oligo_order.csv",
        'optimization_results': f"{final_output_dir}/optimization_results.csv",
        'pool_stats': f"{final_output_dir}/pool_stats.csv"
    }


def split_sequences_by_length(input_file, 
                              output_folder="./split_sequences", 
                              length_threshold=1000):
    """
    读取FASTA文件，根据序列长度分类并保存到不同的文件中。
    
    参数:
        input_fasta (str): 输入的FASTA文件路径
        output_folder (str): 输出文件夹路径
    """
    try:
        # 确保输出文件夹存在
        if not os.path.exists(output_folder):
            os.makedirs(output_folder)
        
        # 读取excel文件
        df = pd.read_excel(input_file)
        sequences = dict(zip(df['Index'], df['Optimized_Sequence']))
        
        # 按长度分类
        short_seqs = {}
        medium_seqs = {}
        long_seqs = {}
        
        for seq_id, sequence in sequences.items():
            # 使用removeATG处理序列
            sequence = removeATG(sequence)
            seq_len = len(sequence)
            if seq_len < length_threshold:
                short_seqs[seq_id] = sequence
            elif seq_len < 2000 & seq_len > length_threshold:
                medium_seqs[seq_id] = sequence
            else:
                long_seqs[seq_id] = sequence
        
        # 保存短序列到fasta文件
        short_output = os.path.join(output_folder, "GFP_1000.fasta")
        with open(short_output, "w") as f:
            for seq_id, sequence in short_seqs.items():
                f.write(f">{seq_id}\n")
                f.write(f"{sequence}\n")
        
        # 保存中等序列到fasta文件
        medium_output = os.path.join(output_folder, "GFP_1000-2000.fasta")
        with open(medium_output, "w") as f:
            for seq_id, sequence in medium_seqs.items():
                f.write(f">{seq_id}\n")
                f.write(f"{sequence}\n")
        
        # 保存长序列到fasta文件
        long_output = os.path.join(output_folder, "GFP.fasta")
        with open(long_output, "w") as f:
            for seq_id, sequence in long_seqs.items():
                f.write(f">{seq_id}\n")
                f.write(f"{sequence}\n")
                
        return True, f"序列已分类保存到 {output_folder} 文件夹中\n" \
                    f"短序列(<1000): {len(short_seqs)}个\n" \
                    f"中等序列(1000-2000): {len(medium_seqs)}个\n" \
                    f"长序列(>2000): {len(long_seqs)}个"
                    
    except Exception as e:
        return False, f"处理序列时出错: {str(e)}"


def create_primer_fasta(primers_dict: Dict[str, str], output_dir: str, req_id: str) -> str:
    """
    根据给定的引物字典创建一个FASTA格式的文件。

    参数:
        primers_dict: Dict[str, str], 包含引物名称和序列的字典。
        output_dir: str, 保存FASTA文件的目录。
        req_id: str, 请求的唯一ID，用于生成文件名。

    返回:
        str: 创建的FASTA文件的完整路径。
    """
    if not os.path.exists(output_dir):
        os.makedirs(output_dir)

    fasta_path = os.path.join(output_dir, f"primers_{req_id}.fasta")

    with open(fasta_path, 'w') as f:
        for name, sequence in primers_dict.items():
            f.write(f">{name}\n")
            f.write(f"{sequence}\n")

    return fasta_path


# 使用示例
if __name__ == "__main__":

    script_path = os.path.dirname(os.path.abspath(__file__))
    optimized_file = os.path.join(script_path, "../test_data/GFP_optimized.xlsx")
    
    # 首先处理序列长度分类
    # success, message = split_sequences_by_length(optimized_file)
    # print(message)
    
    # 然后进行引物设计
    # success, message = oligo_primerize(fasta_file)
    
    # # 最后处理txt文件
    # success, message = process_all_txt_files()
    # print(message)
    
    config_path = os.path.join(script_path, 'omega/configs/GFP_1000.yml')
    # run_genes_from_config(config_path)

    # 运行genes函数
    output_files = run_omega('genes', config_path)
    print("输出文件：")
    for file_type, file_path in output_files.items():
        print(f"{file_type}: {file_path}")