from dnachisel import DnaOptimizationProblem, AvoidPattern, EnforceGCContent, EnforceTranslation, CodonOptimize
from Bio import SeqIO
import os
import pandas as pd

def optimize_sequence(fasta_file, output_file):
    """处理FASTA文件中的所有序列，返回优化后的序列字典"""
    # 读取所有序列
    sequences = read_fasta(fasta_file)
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
        
        # 保存优化后的序列
        if problem.all_constraints_pass():
            optimized_sequences[seq_id] = problem.sequence
    
    # 将所有优化后的序列保存到一个Excel文件
    df = pd.DataFrame({
        'Index': list(optimized_sequences.keys()),
        'Optimized_Sequence': list(optimized_sequences.values())
    })
    df.to_excel(output_file, index=False)
    
    return optimized_sequences

# 读取 FASTA 文件中的所有序列
def read_fasta(file_path):
    sequences = {}
    with open(file_path, 'r') as handle:
        for record in SeqIO.parse(handle, "fasta"):
            sequences[record.id] = str(record.seq)
    return sequences

if __name__ == "__main__":
    fasta_file = "cluster_output/luciferase_sequences_dna.fasta"
    # 从fasta_file中提取文件名（不含路径和扩展名）
    base_name = os.path.splitext(os.path.basename(fasta_file))[0]
    # 生成output_file名称
    output_file = f"{base_name}_optimized_sequences.xlsx"
    optimized_seqs = optimize_sequence(fasta_file, output_file)
    
    print(f"成功优化了 {len(optimized_seqs)} 条序列")
    print(f"优化后的序列已保存到 {output_file}")