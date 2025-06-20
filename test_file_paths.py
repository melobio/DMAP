#!/usr/bin/env python3
"""
Test script for the file paths functionality in protein_cluster_search
"""

import sys
import os
sys.path.append(os.path.join(os.path.dirname(__file__), 'src'))

from protein_cluster_search import protein_cluster_search

def test_file_paths():
    """Test the file paths functionality"""
    
    # Mock data for testing Stage 3
    instruction_stage3 = {
        'instruction': {
            'min_length': ['200'],
            'max_length': ['300'],
            'data': {
                'protein_cluster_dict': {
                    'protein_name': 'luciferase',
                    'Organism': ['Escherichia coli']
                }
            }
        }
    }
    
    print("Testing Stage 3 with detailed file paths...")
    try:
        result3 = protein_cluster_search(instruction_stage3, 3)
        print(f"Stage 3 Response: {result3['response']}")
        print(f"Stage 3 Data Keys: {list(result3['data'].keys())}")
        
        if 'file_paths' in result3['data']:
            print("\nDetailed File Paths:")
            file_paths = result3['data']['file_paths']
            for key, path in file_paths.items():
                print(f"  {key}: {path}")
        
        if 'result_files' in result3['data']:
            print("\nResult Files:")
            result_files = result3['data']['result_files']
            for key, value in result_files.items():
                print(f"  {key}: {value}")
                
    except Exception as e:
        print(f"Error: {str(e)}")

if __name__ == "__main__":
    test_file_paths() 