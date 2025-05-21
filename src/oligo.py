# -*- coding: utf-8 -*-
import primerize
import os
from Bio import SeqIO
import re
import csv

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

def process_all_txt_files(input_folder="./primer_design_result"):
    """
    处理指定文件夹下所有的txt文件，为每个txt文件生成对应的csv文件。
    
    参数:
        input_folder (str): 包含txt文件的文件夹路径
    """
    try:
        # 确保输入文件夹存在
        if not os.path.exists(input_folder):
            raise ValueError(f"文件夹 {input_folder} 不存在")
            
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
            csv_path = os.path.join(input_folder, csv_file)
            
            # 处理每个txt文件
            success, message = extract_primers_to_csv(txt_path, csv_path)
            results.append(f"{txt_file}: {message}")
            
        return True, "\n".join(results)
        
    except Exception as e:
        return False, f"处理文件时出错: {str(e)}"

def oligo_primerize(fasta_file, min_tm=60.0, num_primers=None, min_length=15, max_length=60, 
                  output_folder="./primer_design_result"):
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


def oligo_omega(fasta_file, output_folder="./oligo_result"):
    """
    使用Omega进行引物设计。

    参数:
        fasta_file (str): FASTA文件路径
        output_folder (str): 输出文件夹路径，默认'./oligo_result'
    """
    

# 使用示例
if __name__ == "__main__":
    # fasta_file = "optimized_sequences.fasta"
    # success, message = oligo_primerize(fasta_file)
    # print(message)
    
    # 处理所有txt文件
    success, message = process_all_txt_files()
    print(message)