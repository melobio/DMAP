import sys
import os
import uuid
# 获取项目根目录
project_root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# 添加src目录到sys.path
sys.path.append(os.path.join(project_root, 'src'))
# 添加llm_utils目录到sys.path
sys.path.append(os.path.join(project_root, 'src', 'llm_utils'))


from src.protein_mutation_search import search_cluster_uniport_protein
from src.codon_optimize import optimize_sequence
from src.oligo import run_omega

req_id = uuid.uuid4().hex
print(f"本次请求ID: {req_id}")

# 1. 搜索蛋白质序列
info = search_cluster_uniport_protein(query="luciferase", 
                                   organism="Escherichia coli", 
                                   min_length=200, max_length=300, size=500,  
                                   cluster_dir="cluster_output",
                                   req_id=req_id)

# 2. 优化序列
optimize_sequence(fasta_file=f"./luciferase_sequences_dna_{req_id}.fasta", 
                  output_dir=f"./optimized_sequences_{req_id}",
                  req_id=req_id)

# 3. 设计引物
script_path = os.path.dirname(os.path.abspath(__file__))
config_path = os.path.join(script_path, '../src/omega/configs/GFP_1000.yml')

output_files = run_omega('genes', config_path, req_id=req_id)
print("输出文件：")
for file_type, file_path in output_files.items():
    print(f"{file_type}: {file_path}")