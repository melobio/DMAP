import os
import re
import json
import logging
from Bio import Entrez
from src.codon_optimize import optimize_sequence
from src.oligo import run_omega
import uuid

# 设置日志级别
logging.basicConfig(format='%(levelname)s:%(message)s', level=logging.INFO)
# 关闭 requests 库的调试日志
logging.getLogger('urllib3').setLevel(logging.WARNING)
logging.getLogger('requests').setLevel(logging.WARNING)

Entrez.email = "912837656@qq.com"
Entrez.api_key = "24e5b06635f7b32dbd9b89c178a3caf3f009" #"db4b31edb00e220c3dd378908403eddbc308"
logging.basicConfig(format='%(levelname)s:%(message)s', level=logging.DEBUG)

def protein_optimization_primer_design(instruction, stage):
    """
    蛋白质序列优化和引物设计集成功能
    
    处理流程：
    1. 接收DNA序列文件（已反向翻译）（protein_cluster_search.py）
    2. 密码子优化
       ├── 调用 optimize_sequence()
       ├── 生成优化后的DNA序列
       └── 保存为Excel格式
    3. 引物设计（使用omega）
    4. 运行omega
    """
    try:
        # 获取请求ID
        req_id = instruction.get('req_id', uuid.uuid4().hex)
        
        # Stage 1: 接收DNA序列文件
        if stage == 1:
            stage += 1
            
            # 获取search_responses
            search_responses = instruction.get('instruction', {}).get('search_responses', {})
            search_type = search_responses.get('search_type')
            if search_type != 'protein_cluster_type':
                return {
                    "response": f"Unsupported search type: {search_type}",
                    "stage": 1,
                    "state": 'stop'
                }
                
            # 获取数据
            data = search_responses.get('data', {})
            if not data:
                return {
                    "response": "No data found in search_responses",
                    "stage": 1,
                    "state": 'stop'
                }
                
            # 获取文件
            dna_file = data.get('dna_fasta_file')
            
            if not dna_file or not os.path.exists(dna_file):
                return {
                    "response": "DNA sequence file not found",
                    "stage": 1,
                    "state": 'stop'
                }
            
            # 创建输出目录
            output_dir = '/reference_data/protein_optimization_data'
            # os.makedirs(output_dir, exist_ok=True)
            
            try:
                # Stage 2: 密码子优化
                excel_file = optimize_sequence(
                    fasta_file=dna_file,
                    output_dir=output_dir,
                    req_id=req_id
                )
                
                # Stage 3: 引物设计（使用omega）
                script_path = os.path.dirname(os.path.abspath(__file__))
                config_path = os.path.join(script_path, 'omega/configs/GFP_1000.yml')
                
                # Stage 4: 运行omega
                output_files = run_omega('genes', config_path, req_id=req_id)
                
                # 返回结果
                return {
                    "response": "Successfully completed protein optimization and primer design",
                    "stage": 1,
                    "state": 'stop',
                    "data": {
                        "protein_opt_dict": {
                            "protein_name": data.get('protein_cluster_dict', {}).get('protein_name', ''),
                            "req_id": req_id,
                            "optimization_results": {
                                "input_file": dna_file,
                                "excel_file": excel_file,
                                "output_dir": output_dir
                            },
                            "omega_results": output_files
                        }
                    }
                }
                
            except Exception as e:
                return {
                    "response": f"Error during optimization or primer design: {str(e)}",
                    "stage": 1,
                    "state": 'error'
                }
                
        else:
            return {
                "response": f"Unsupported stage: {stage}",
                "stage": stage,
                "state": 'stop'
            }
            
    except Exception as e:
        return {
            "response": f"Error in protein_optimization_primer_design: {str(e)}",
            "stage": stage,
            "state": 'error'
        }


def extract_json_response(response):
    """
    从LLM响应中提取JSON数据
    """
    try:
        return json.loads(response)
    except json.JSONDecodeError:
        # 尝试从markdown代码块中提取JSON
        match = re.search(r'```json\n(.*?)\n```', response, re.DOTALL)
        if match:
            return json.loads(match.group(1))
        else:
            raise ValueError("无法解析JSON响应")


def generate_request_id():
    """生成唯一的请求ID"""
    return str(uuid.uuid4())[:8]

