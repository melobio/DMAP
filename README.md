# DMAP

DMAP, an AI-driven multi-agent system that integrates interactive search, design and experiment execution to enable scalable DNA assembly

## Features

- **Protein Synthesis Search**: Search and cluster protein sequences from UniProt, perform codon optimization, and design primers using OMEGA or PCA workflows
- **Protein Mutation Search**: Search for protein mutations, download gene sequences, and design primers for specific regions
- **Protocol Agent**: Design and generate automated protocols for library construction using various reagent kits

## Core Components

- `src/protein_synthesis_search.py` - Protein synthesis workflow
- `src/protein_mutation_search.py` - Protein mutation analysis
- `src/protocol_agent.py` - Protocol design and generation
- `src/app_dev.py` - Main FastAPI application

## Dependencies

- FastAPI for web API
- BioPython for biological sequence processing
- CD-HIT for sequence clustering
- DNAChisel for codon optimization
- Primerize for primer design
- OMEGA for gene assembly optimization

## Installation

1. Install Python dependencies:
```bash
pip install -r requirements.txt
```

2. Install `Primerize` dependency:
```shell
cd depends/Primerize/
python setup.py build
python setup.py install
```

3. Set up configuration in `src/config.json`
```shell
cp src/config.json.example src/config.json
vim src/config.json
```

4. Run the application:
```bash
python src/app_dev.py
```

## Usage

The application provides REST API endpoints and WebSocket connections for:
- Protein sequence search and analysis
- Mutation detection and primer design
- Automated protocol generation
- File upload and download

## Directory Structure

```
src/
├── app_dev.py                 # Main FastAPI application
├── protein_synthesis_search.py # Protein synthesis workflow
├── protein_mutation_search.py  # Protein mutation analysis
├── protocol_agent.py          # Protocol design
├── codon_optimize.py          # Codon optimization
├── oligo.py                   # Oligo design tools
├── tools.py                   # Utility functions
├── llm_utils/                 # LLM integration
├── logic/                     # Business logic
├── omega/                     # OMEGA gene assembly
└── cd-hit-v4.6.8-2017-1208/  # CD-HIT clustering tool
```
