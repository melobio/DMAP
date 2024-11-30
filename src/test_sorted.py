from operator import itemgetter

# 排序函数
def sort_genomes(genomes):
    # 定义排序的关键字（优先级顺序）
    def sorting_key(genome):
        # 优先级1: 代表性是reference genome
        representative_priority = 0 if genome['representative'] == 'reference genome' else 1
        
        # 优先级2: assembly_level是Complete Genome
        assembly_level_priority = 0 if genome['assembly_level'] == 'Complete Genome' else 1
        
        # 优先级3: accession是否是GCF
        accession_priority = 0 if genome['accession'].startswith('GCF') else 1
        
        # 优先级4: scaffold_n50 和 contig_n50
        # 对于GCF，按scaffold_n50从大到小排序
        if genome['accession'].startswith('GCF'):
            n50_priority = -genome['scaffold_n50']
        else:  # 对于GCA，按contig_n50从大到小排序
            n50_priority = -genome['contig_n50']
        
        # 返回一个元组，元组的第一个元素会被作为排序的主要依据，第二个元素作为次要依据，依此类推
        return (representative_priority, assembly_level_priority, accession_priority, n50_priority)

    # 按照定义的排序规则排序字典列表
    return sorted(genomes, key=sorting_key)

# 示例数据
genomes = [
    #{'accession': 'GCF_009858895.2', 'representative': 'reference genome', 'taxid': 2697049, 'genus': 'Betacoronavirus', 'species': 'Severe acute respiratory syndrome-related coronavirus', 'organism_name': 'Severe acute respiratory syndrome coronavirus 2', 'infraspecific_name': 'na', 'isolate': 'Wuhan-Hu-1', 'assembly_level': 'Complete Genome', 'ftp_path': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/858/895/GCF_009858895.2_ASM985889v3', 'group': 'viral', 'name': 'Severe acute respiratory syndrome coronavirus 2 Wuhan-Hu-1', 'origin': 'refseq', 'contig_n50': 29903.0, 'scaffold_n50': 29903.0, 'total_sequence_length': 29903.0},
    #{'accession': 'GCA_009948465.1', 'representative': 'na', 'taxid': 2697049, 'genus': 'Betacoronavirus', 'species': 'Severe acute respiratory syndrome-related coronavirus', 'organism_name': 'Severe acute respiratory syndrome coronavirus 2', 'infraspecific_name': 'na', 'isolate': 'WIV04', 'assembly_level': 'Complete Genome', 'ftp_path': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/009/948/465/GCA_009948465.1_ASM994846v1', 'group': 'viral', 'name': 'Severe acute respiratory syndrome coronavirus 2 WIV04', 'origin': 'genbank', 'contig_n50': 29891.0, 'scaffold_n50': 29891.0, 'total_sequence_length': 29891.0},
    {'accession': 'GCA_009948525.1', 'representative': 'na', 'taxid': 2697049, 'genus': 'Betacoronavirus', 'species': 'Severe acute respiratory syndrome-related coronavirus', 'organism_name': 'Severe acute respiratory syndrome coronavirus 2', 'infraspecific_name': 'na', 'isolate': 'WIV06', 'assembly_level': 'Complete Genome', 'ftp_path': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/009/948/525/GCA_009948525.1_ASM994852v1', 'group': 'viral', 'name': 'Severe acute respiratory syndrome coronavirus 2 WIV06', 'origin': 'genbank', 'contig_n50': 29854.0, 'scaffold_n50': 29854.0, 'total_sequence_length': 29854.0},
    {'accession': 'GCA_009937905.1', 'representative': 'na', 'taxid': 2697049, 'genus': 'Betacoronavirus', 'species': 'Severe acute respiratory syndrome-related coronavirus', 'organism_name': 'Severe acute respiratory syndrome coronavirus 2', 'infraspecific_name': 'na', 'isolate': 'SARS-CoV-2/human/USA/WA-CDC-02982586-001/2020', 'assembly_level': 'Complete Genome', 'ftp_path': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/009/937/905/GCA_009937905.1_ASM993790v1', 'group': 'viral', 'name': 'Severe acute respiratory syndrome coronavirus 2 SARS-CoV-2/human/USA/WA-CDC-02982586-001/2020', 'origin': 'genbank', 'contig_n50': 29882.0, 'scaffold_n50': 29882.0, 'total_sequence_length': 29882.0},
    {'accession': 'GCA_009937915.1', 'representative': 'na', 'taxid': 2697049, 'genus': 'Betacoronavirus', 'species': 'Severe acute respiratory syndrome-related coronavirus', 'organism_name': 'Severe acute respiratory syndrome coronavirus 2', 'infraspecific_name': 'na', 'isolate': 'SARS-CoV-2/human/USA/IL-CDC-02983522-001/2020', 'assembly_level': 'Complete Genome', 'ftp_path': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/009/937/915/GCA_009937915.1_ASM993791v1', 'group': 'viral', 'name': 'Severe acute respiratory syndrome coronavirus 2 SARS-CoV-2/human/USA/IL-CDC-02983522-001/2020', 'origin': 'genbank', 'contig_n50': 29882.0, 'scaffold_n50': 29882.0, 'total_sequence_length': 29882.0},
    #{'accession': 'GCA_009858895.3', 'representative': 'reference genome', 'taxid': 2697049, 'genus': 'Betacoronavirus', 'species': 'Severe acute respiratory syndrome-related coronavirus', 'organism_name': 'Severe acute respiratory syndrome coronavirus 2', 'infraspecific_name': 'na', 'isolate': 'Wuhan-Hu-1', 'assembly_level': 'Complete Genome', 'ftp_path': 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/009/858/895/GCA_009858895.3_ASM985889v3', 'group': 'viral', 'name': 'Severe acute respiratory syndrome coronavirus 2 Wuhan-Hu-1', 'origin': 'genbank', 'contig_n50': 29903.0, 'scaffold_n50': 29903.0, 'total_sequence_length': 29903.0}
    # 这里可以添加更多字典数据
]

# 排序后的结果
sorted_genomes = sort_genomes(genomes)

# 输出排序后的字典数据
for genome in sorted_genomes:
    print(genome['accession'], genome['name'])
