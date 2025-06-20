import pytest
from unittest.mock import patch, MagicMock
from src.protein_cluster_search import protein_cluster_search

@pytest.fixture
def mock_instruction():
    return {
        'conversation': [
            {'role': 'user', 'content': 'I want to search for insulin protein.'}
        ],
        'instruction': {'data': {}}
    }

# Mock LLM response for stage 1
mock_llm_response_stage1 = MagicMock()
mock_llm_response_stage1.choices = [MagicMock()]
mock_llm_response_stage1.choices[0].message.content = '{"protein_name": "insulin"}'

# Mock protein search results
mock_protein_sequences = [
    {'Protein ID': 'P1', 'Protein Name': 'insulin', 'Organism': 'homo sapiens', 'Protein Sequence': 'MKT...', 'Length': '110', 'gene_names': ['INS'], 'function': '', 'subcellular_location': '', 'tissue_specificity': ''},
    {'Protein ID': 'P2', 'Protein Name': 'insulin', 'Organism': 'homo sapiens', 'Protein Sequence': 'MKL...', 'Length': '120', 'gene_names': ['INS'], 'function': '', 'subcellular_location': '', 'tissue_specificity': ''},
    {'Protein ID': 'P3', 'Protein Name': 'insulin', 'Organism': 'homo sapiens', 'Protein Sequence': 'MKA...', 'Length': '130', 'gene_names': ['INS'], 'function': '', 'subcellular_location': '', 'tissue_specificity': ''},
]

@patch('src.protein_cluster_search.get_llm_chat_completion', return_value=mock_llm_response_stage1)
def test_stage1_extracts_protein_and_organism(mock_llm, mock_instruction):
    result = protein_cluster_search(mock_instruction, stage=1)
    assert result['stage'] == 2
    assert 'protein_cluster_dict' in result['data']
    assert result['data']['protein_cluster_dict']['protein_name'] == 'insulin'
    assert result['operations'][0]['key'] == 'organism'

@patch('src.protein_cluster_search.search_uniprot_one')
def test_stage2_shows_protein_count_and_length_range(mock_search, mock_instruction):
    # Mock search results
    mock_search.return_value = (None, mock_protein_sequences)
    
    # Prepare instruction for stage 2
    instruction = {
        'conversation': [],
        'instruction': {
            'data': {
                'protein_cluster_dict': {
                    'protein_name': 'insulin'
                }
            },
            'organism': ['homo sapiens']
        }
    }
    result = protein_cluster_search(instruction, stage=2)
    assert result['stage'] == 3
    assert 'Found 3 protein sequences' in result['response']
    assert 'range from 110 to 130' in result['response']
    assert result['operations'][0]['key'] == 'min_length'
    assert result['operations'][1]['key'] == 'max_length'

@patch('src.protein_cluster_search.search_uniprot_one')
def test_stage3_filters_and_shows_proteins(mock_search, mock_instruction):
    # Mock search results
    mock_search.return_value = (None, mock_protein_sequences)
    
    # Prepare instruction for stage 3
    instruction = {
        'conversation': [],
        'instruction': {
            'data': {
                'protein_cluster_dict': {
                    'protein_name': 'insulin',
                    'Organism': ['homo sapiens'],
                    'search_results': mock_protein_sequences
                }
            },
            'min_length': ['115'],
            'max_length': ['125']
        }
    }
    result = protein_cluster_search(instruction, stage=3)
    assert result['stage'] == 4
    assert 'Found 1 sequences' in result['response']
    assert len(result['operations'][0]['options']) == 1
    assert result['operations'][0]['options'][0]['Length'] == '120'

@patch('src.protein_cluster_search.save_to_fasta')
@patch('src.protein_cluster_search.cluster_proteins')
@patch('src.protein_cluster_search.protein_seq_reverse_translate')
def test_stage4_processes_selected_protein(mock_reverse, mock_cluster, mock_save, mock_instruction):
    # Prepare instruction for stage 4
    instruction = {
        'conversation': [],
        'instruction': {
            'data': {
                'protein_cluster_dict': {
                    'protein_name': 'insulin',
                    'Organism': ['homo sapiens']
                }
            },
            'protein_select': [mock_protein_sequences[0]]  # Select first protein
        }
    }
    result = protein_cluster_search(instruction, stage=4)
    assert result['stage'] == 5
    assert 'Successfully processed protein sequence' in result['response']
    assert 'result_files' in result['data']

@patch('src.protein_cluster_search.search_uniprot_one')
def test_stage2_no_proteins_found(mock_search, mock_instruction):
    # Mock empty search results
    mock_search.return_value = (None, [])
    
    instruction = {
        'conversation': [],
        'instruction': {
            'data': {
                'protein_cluster_dict': {
                    'protein_name': 'notfound'
                }
            },
            'organism': ['unknown']
        }
    }
    result = protein_cluster_search(instruction, stage=2)
    assert result['stage'] == 3
    assert 'no search results found' in result['response'].lower()

@patch('src.protein_cluster_search.search_uniprot_one')
def test_stage3_no_sequences_in_length_range(mock_search, mock_instruction):
    instruction = {
        'conversation': [],
        'instruction': {
            'data': {
                'protein_cluster_dict': {
                    'protein_name': 'insulin',
                    'Organism': ['homo sapiens'],
                    'search_results': mock_protein_sequences
                }
            },
            'min_length': ['200'],
            'max_length': ['300']
        }
    }
    result = protein_cluster_search(instruction, stage=3)
    assert result['stage'] == 3
    assert 'No protein sequences found in the specified length range' in result['response'] 