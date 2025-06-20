# 蛋白质优化和引物设计详细流程（最终版）

## 概述

本文档详细说明了 `protein_optimization_primer_design.py` 如何接收来自 `protein_cluster_search.py` 的结果，并完成**密码子优化 + 引物设计**的完整流程。

## 处理流程

```
1. 接收DNA序列文件（已反向翻译）（protein_cluster_search.py）
   ↓
2. 密码子优化
   ├── 调用 optimize_sequence()
   ├── 生成优化后的DNA序列
   └── 保存为Excel格式
   ↓
3. 引物设计（使用omega）
   ↓
4. 运行omega
```

## 详细步骤说明

### Stage 1: 接收DNA序列文件

#### 输入数据结构
```python
instruction = {
    'search_responses': {
        'search_type': 'protein_cluster_type',
        'data': {
            'protein_cluster_dict': {
                'protein_name': 'luciferase',
                'Organism': ['Escherichia coli']
            },
            'file_paths': {
                'dna_sequences': '/path/to/dna.fasta'  # 已经反向翻译的DNA序列
            }
        }
    }
}
```

### Stage 2: 密码子优化

#### 调用optimize_sequence()
```python
# 使用codon_optimize.py中的optimize_sequence函数
optimized_sequences, excel_file = optimize_sequence(
    fasta_file=dna_file,
    output_dir=output_dir,
    req_id=req_id
)
```

#### 优化结果格式
```python
# Excel文件格式
{
    'Index': ['seq1', 'seq2', ...],
    'Optimized_Sequence': ['ATGC...', 'ATGC...', ...]
}
```

### Stage 3: 引物设计

#### 配置omega
```python
# 获取配置文件路径
script_path = os.path.dirname(os.path.abspath(__file__))
config_path = os.path.join(script_path, 'omega/configs/GFP_1000.yml')
```

### Stage 4: 运行omega

#### 调用run_omega
```python
output_files = run_omega('genes', config_path, req_id=req_id)
```

## 输出结果

### 优化结果
```python
{
    "protein_name": "luciferase",
    "req_id": "unique_request_id",
    "optimization_results": {
        "input_file": "/path/to/input.fasta",
        "excel_file": "/path/to/analysis.xlsx",
        "output_dir": "/path/to/output"
    },
    "omega_results": {
        "oligo_order": "/path/to/oligo_order.csv",
        "optimization_results": "/path/to/optimization_results.csv",
        "pool_stats": "/path/to/pool_stats.csv"
    }
}
```

## 错误处理

### 1. 输入验证错误
```python
if not dna_file or not os.path.exists(dna_file):
    return {
        "response": "DNA sequence file not found",
        "stage": 1,
        "state": 'stop'
    }
```

### 2. 优化错误
```python
try:
    optimized_sequences, excel_file = optimize_sequence(...)
except Exception as e:
    return {
        "response": f"Error during optimization: {str(e)}",
        "stage": 1,
        "state": 'error'
    }
```

### 3. Omega错误
```python
try:
    output_files = run_omega(...)
except Exception as e:
    return {
        "response": f"Error during omega run: {str(e)}",
        "stage": 1,
        "state": 'error'
    }
```

## 使用示例

```python
# 从protein_cluster_search.py接收结果
cluster_search_result = {
    'search_responses': {
        'search_type': 'protein_cluster_type',
        'data': {
            'protein_cluster_dict': {
                'protein_name': 'luciferase',
                'Organism': ['Escherichia coli']
            },
            'file_paths': {
                'dna_sequences': '/path/to/dna.fasta'
            }
        }
    }
}

# 调用优化和引物设计
result = protein_optimization_primer_design(cluster_search_result, 1)
```

## 注意事项

1. **输入要求**：
   - 必须是已经反向翻译的DNA序列
   - 必须是FASTA格式
   - 文件必须存在且可读

2. **优化结果**：
   - 优化后的序列保存在Excel文件中
   - Excel文件包含序列ID和优化后的序列

3. **Omega配置**：
   - 使用 `GFP_1000.yml` 作为配置文件
   - 配置文件路径固定

4. **文件管理**：
   - 所有输出文件都保存在 `reference_data/protein_optimization_data` 目录
   - 使用唯一的 `req_id` 区分不同的运行结果

## 依赖关系

### 核心依赖
- `codon_optimize.py`: 提供 `optimize_sequence` 函数
- `oligo.py`: 提供 `run_omega` 函数
- `omega/code/omega.py`: 提供核心优化功能 