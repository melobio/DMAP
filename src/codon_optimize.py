from dnachisel import DnaOptimizationProblem, AvoidPattern, EnforceGCContent, EnforceTranslation, CodonOptimize
from Bio import SeqIO
import os
import pandas as pd
import uuid
import logging

def optimize_sequence(fasta_file, output_dir, req_id):
    """处理FASTA文件中的所有序列，返回优化后的序列字典"""
    
    base_name = os.path.splitext(os.path.basename(fasta_file))[0]
    output_file = os.path.join(output_dir, f"{req_id}_{base_name}_optimized_sequences.xlsx")
    
    # 读取所有序列
    sequences = read_fasta(fasta_file)
    logging.info(f"Read {len(sequences)} sequences from {fasta_file} for optimization.")
    
    optimized_sequences = {}

    # 处理每个序列
    for seq_id, sequence in sequences.items():
        problem = DnaOptimizationProblem(
            sequence=sequence,
            constraints=[
                AvoidPattern("BsaI_site"),
                EnforceGCContent(mini=0.3, maxi=0.7, window=100),
                EnforceTranslation()
            ],
            objectives=[CodonOptimize(species='e_coli')]
        )
        
        # 解决约束并优化
        problem.resolve_constraints()
        problem.optimize()
        
        # 获取每个约束的通过情况
        reports = problem.constraints_reports
        all_passed = problem.all_constraints_pass()
        
        # 记录日志
        logging.info(f"--- Processing sequence: {seq_id} ---")
        logging.info(f"Overall status: {'PASS' if all_passed else 'FAIL'}")
        for report in reports:
            logging.info(f"  - Constraint: {report.constraint}, Status: {'PASS' if report.passes else 'FAIL'}, Message: {report.message}")

        # 保存优化后的序列
        if all_passed:
            optimized_sequences[seq_id] = problem.sequence
    
    # 将所有优化后的序列保存到一个Excel文件
    df = pd.DataFrame({
        'Index': list(optimized_sequences.keys()),
        'Optimized_Sequence': list(optimized_sequences.values())
    })
    df.to_excel(output_file, index=False)
    
    return optimized_sequences, output_file

# 读取 FASTA 文件中的所有序列
def read_fasta(file_path):
    sequences = {}
    with open(file_path, 'r') as handle:
        for record in SeqIO.parse(handle, "fasta"):
            sequences[record.id] = str(record.seq)
    return sequences

if __name__ == "__main__":
    fasta_file = "test_data/cluster_output/luciferase_sequences_dna.fasta"
    # 从fasta_file中提取文件名（不含路径和扩展名）
    # 生成output_file名称
    output_dir = "test_data/cluster_output/"
    optimized_seqs, output_file = optimize_sequence(fasta_file, output_dir)
    
    print(f"成功优化了 {len(optimized_seqs)} 条序列")
    print(f"优化后的序列已保存到 {output_file}")