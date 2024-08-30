# This is a sample Python script.

# Press ⌃R to execute it or replace it with your code.
# Press Double ⇧ to search everywhere for classes, files, tool windows, actions, and settings.

from olivar import build, tiling#, save, validate
import os
import re
import pandas as pd
import ast


#print(os.path.abspath('./'))
candidates_dict = {}

# second round
round2_exclude_dict = {}



if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description='引物设计代码')
    parser.add_argument('--fasta_path', help='the path of fasta file')
    parser.add_argument('--out_path', help='the path of output')
    parser.add_argument('--gene_name', help='the gene name')
    parser.add_argument('--start_pos', type=int, nargs='?', const=1, default=0,help='the start_pos')
    parser.add_argument('--end_pos', type=int, nargs='?', const=1, default=0, help='the end_pos')
    parser.add_argument('--snp_path', help='the path of snp file',default=None)
    parser.add_argument('--max_amp_len',type=int, help='Maximum amplicon length',default=300)
    parser.add_argument('--min_amp_len', type=int,help='Minimum amplicon length',default=150)
    parser.add_argument('--temperature', type=int,help='PCR annealing temperature',default=55)
    parser.add_argument('--min_GC',type=int, help='Minimum GC content of a primer',default=40)
    parser.add_argument('--max_GC',type=int, help='Maximum GC content of a primer',default=60)
    parser.add_argument('--max_len', type=int,help='Maximum length of a primer',default=23)
    args = parser.parse_args()
    fasta_path =args.fasta_path
    out_path = args.out_path
    var_path = args.snp_path

    max_amp_len = int(args.max_amp_len)
    min_amp_len = int(args.min_amp_len)
    temperature = int(args.temperature)
    min_GC = int(args.min_GC)
    max_GC = int(args.max_GC)
    max_len = int(args.max_len)

    gene_name = args.gene_name
    if args.start_pos:
        print('开始进行引物设计')
        build(
            fasta_path = fasta_path,
            var_path = var_path,
            BLAST_db = None,
            ## 一定要写makeblastdb得出的数据库name
            #BLAST_db = '/Users/wangyi/PycharmProjects/pcr_1/twt_设计/dt1/dt1_db/dt1_db', ## 一定要写makeblastdb得出的数据库name
            #BLAST_db= '/Users/wangyi/PycharmProjects/pcr_1/primer_agent/snp_target_typing/db_NC_000962.3/NC_000962',
            #Optional, path to the BLAST database.
            # Note that this path should end with the name of the BLAST database (e.g., "example_input/Human/GRCh38_primary").
            out_path = out_path,
            title = f'primer_design_{gene_name}', # Name of the Olivar reference file [olivar-ref].
            threads = 1 ,# Number of threads.
            start_pos=int(args.start_pos),
            end_pos=int(args.end_pos),
        )
    else:
        build(
            fasta_path=fasta_path,
            # fasta_path = './test/pMaIC2X-DT-140E-MBP_2.fa', # Path to the fasta reference sequence.
            var_path=var_path,
            BLAST_db=None,
            #         BLAST_db = '/Users/wangyi/PycharmProjects/pcr_1/primer_agent/plasmid/db/dt_7k',
            ## 一定要写makeblastdb得出的数据库name
            # BLAST_db = '/Users/wangyi/PycharmProjects/pcr_1/twt_设计/dt1/dt1_db/dt1_db', ## 一定要写makeblastdb得出的数据库name
            # BLAST_db= '/Users/wangyi/PycharmProjects/pcr_1/primer_agent/snp_target_typing/db_NC_000962.3/NC_000962',
            # Optional, path to the BLAST database.
            # Note that this path should end with the name of the BLAST database (e.g., "example_input/Human/GRCh38_primary").
            out_path=out_path,
            #         out_path = './test/', # Output directory.
            title=f'primer_design_{gene_name}',  # Name of the Olivar reference file [olivar-ref].
            threads=1,  # Number of threads.
        )

    tiling(
        #ref_path='./hsp65/hsp65-ref.olvr',  # Path to the Olivar reference file (.olvr).
        #ref_path='./primer_agent/snp_target_typing/20240119_target_typing_ref.olvr',
        #ref_path='./primer_agent/plasmid/20240123_plasmid_ref.olvr',
        ref_path=f'/reference_data/primer_result/primer_design_{gene_name}.olvr',

        #out_path='./hsp65/design',  # Output directory.
        out_path=out_path,
        #out_path='./twt_设计/dt1/round2/',

        # title='dt1-p-design',  # Name of this design [olivar-design].
        #title='mtb23_no_species-p-design',
        title=f'primer_design_{gene_name}_result',
#         title='dt1_round2_design10',

        # max_amp_len=int(args.max_amp_len),  # Maximum amplicon length [420].
        # min_amp_len=int(args.min_amp_len),  # Minimum amplicon length. 0.9*{max-amp-len} if set as None. Minimum 120.
        max_amp_len=max_amp_len,  # Maximum amplicon length [420].
        min_amp_len=min_amp_len,  # Minimum amplicon length. 0.9*{max-amp-len} if set
        # max_amp_len=270,  # Maximum amplicon length [420].
        # min_amp_len=210,  # Minimum amplicon length. 0.9*{max-amp-len} if set
        w_egc=1,  # Weight for extreme GC content [1.0].
        w_lc=1,  # Weight for low sequence complexity [1.0].
        w_ns=1,  # Weight for non-specificity [1.0]. dt7k:5;
        w_var=1,  # Weight for variations [1.0].

        temperature=temperature,  # PCR annealing temperature [60.0].
        salinity=0.18,  # Concentration of monovalent ions in units of molar [0.18].
        dG_max=-11.8,  # Maximum free energy change of a primer in kcal/mol [-11.8].
        min_GC=float(min_GC/100),  # Minimum GC content of a primer [0.2].
        max_GC=float(max_GC/100),  # Maximum GC content of a primer [0.75].
        min_complexity=0.1,  # Minimum sequence complexity of a primer [0.4].
        max_len=max_len,  # Maximum length of a primer [36].
        #check_var=True,  # Filter out primer candidates with variations within 5nt of 3' end [False].
        # Setting check_var=True is not recommended when a lot of variations are provided,
        # since this would significantly reduce the number of primer candidates.

        fP_prefix='',  # Prefix of forward primer. Empty string '' by default.
        rP_prefix='',  # Prefix of reverse primer. Empty string '' by default.

        seed=10,  # Random seed for optimizing primer design regions and primer dimer [10].
        threads=10,  # Number of threads.
        species_primer_candidates=candidates_dict,
        exclude_dict=round2_exclude_dict,
    )

# See PyCharm help at https://www.jetbrains.com/help/pycharm/
