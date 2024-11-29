'''
1. redesign -- 特异性的场景
    场景：物种鉴定、蛋白、遗传病/肿瘤
    non-target定义：基于场景确定non-target是什么？如果是蛋白/遗传病/肿瘤，意味着non-target可能该基因组的非primer其他区域；如果是物种鉴定，意味着可能是其他物种
    non-target来源：（1）用户提供；（2）基因组去除当前设计的序列（蛋白/遗传病/肿瘤）；（3）选择 core-nt 库作为背景（或已建立的代表性序列组成的DB）；core-nt，代表性物种DB都已下载

    可能最简单的方式：直接count - 1（假设提供的序列里已经包含引物设计的区域，则一定会比对到当前引物的位置，因此count-1 就是比对到其它位置）


2. 使用，可以直接导入全部函数，
    调用：BLAST_seq(s_raw, non_target_fasta, spec_blast_conf, minus=True)
    s_raw：要分析的primer
    non_target_fasta：用户输入的non_target，格式为fasta（流程依次进行 make blastdb > blast > parse result > return count）
    spec_blast_conf：配置，包括输出路径、blast的模式、线程
        例子：
        tmp_id = generate_random_string()
        spec_blast_conf = {
            'title': 'human',
            'db': f'/home/QShe/workspace/pcr/PrimeGen/{tmp_id}',
            'mode': 'precise',
            'thread': '20',
            'blast_out': f'{tmp_id}_blast.out'
        }
    minus: 默认采用简化模式（True），即non_target包含了引物的设计区域，因此blast的结果一定包含该位置，所以-1 则为非特异性比对的情况
'''

import os, sys
from Bio.Blast import NCBIXML
import random
import string

def generate_random_string(length=6):
    chars = string.ascii_letters + string.digits
    first_char = random.choice(string.ascii_letters)
    remaining_chars = ''.join(random.choices(chars, k=length - 1))
    return first_char + remaining_chars

def buildNCBIdb(file, title, db):  ## db: 包含输出目录，不加目录则输出到当前目录
    ## makeblastdb 确保在PATH路径可访问，或替换成绝对路径
    os.system(f'makeblastdb -in {file} -dbtype nucl -title {title} -parse_seqids -hash_index -out {db}')

def runNCBI(s_raw, db, mode, thread, blast_fa, blast_out):
    '''
    参考olivar非特异性的评估：
        precise：类似Primer-BLAST的方式，考虑3’端的匹配情况
        rough：只要匹配上即累计count
    '''
    config = None
    if mode == 'precise':
        # referred to Primer-BLAST paper
        config = {
            'outfmt': 5, # xml
            'evalue': 5000, 
            'reward': 1, 
            'penalty': -1, 
            'gapopen': 2, 
            'gapextend': 1
        }
    elif mode == 'rough':
        # default of blastn-short
        config = {
            'outfmt': 6, # tabular
            'evalue': 10, 
            'reward': 1, 
            'penalty': -3, 
            'gapopen': 5, 
            'gapextend': 2
        }

    config = {k: str(v) for k, v in config.items()}

    with open(blast_fa, 'w') as out:
        out.write('>qseq\n')
        out.write(f'{s_raw}\n')
    
    # cmd = (f"echo -e '>qseq\\n' | blastn -db {db} -out {blast_out} " + 
    cmd = (f"blastn -query {blast_fa} -db {db} -out {blast_out} " + 
        f"-task blastn-short -num_threads {thread} -outfmt {config['outfmt']} -evalue {config['evalue']} " + 
        f"-reward {config['reward']} -penalty {config['penalty']} -gapopen {config['gapopen']} " + 
        f"-gapextend {config['gapextend']}")
    # print(cmd)
    os.system(cmd)

def parseBlast(BLAST_output, mode):
    '''
    参考olivar非特异性分析的解析：
        根据 blast 的输出模式解析，返回count
    '''
    all_count = []
    all_loc = []
    with open(BLAST_output, 'r') as handle:
        if mode == 'precise':
            all_records = NCBIXML.parse(handle)
            for record in all_records:      ## 对于每条序列
                # single BLAST query
                count = 0
                loc_dict = {}
                qlen = record.query_letters
                for alignment in record.alignments:        ## 比对到多个
                    loc_list = []
                    for hsp in alignment.hsps:
                        if (hsp.query_end == qlen) and \
                        (hsp.match[-5:].count(' ')<2) and \
                        (hsp.identities>qlen-5):
                            # no 3' overhang
                            # no more than 1 mismatch within 5nt at 3'end
                            # no more than 4 total mismatches
                            loc_list.append((hsp.sbjct_start, hsp.sbjct_end, record.query))
                            count += 1
                    if loc_list:
                        loc_dict[alignment.accession] = loc_list
                all_count.append(count)   ## 记录每个query的满足条件的数目
                all_loc.append(loc_dict)  ## 记录每个query的满足条件的具体信息
        elif mode == 'rough':             ## 直接统计数值，上述的需要符合条件才算
            '''
            1. qseqid      query or source (e.g., gene) sequence id
            2. sseqid      subject  or target (e.g., reference genome) sequence id
            3. pident      percentage of identical matches
            4. length      alignment length (sequence overlap)
            5. mismatch    number of mismatches
            6. gapopen     number of gap openings
            7. qstart      start of alignment in query
            8. qend        end of alignment in query
            9. sstart      start of alignment in subject
            10. send        end of alignment in subject
            11. evalue      expect value
            12. bitscore    bit score
            '''
            # get first hsp
            hsp = handle.readline()[:-1].split('\t')
            query_name = hsp[0]
            count = 1
            for line in handle:
                hsp = line[:-1].split('\t')
                if hsp[0] == query_name:
                    count += 1
                else:
                    # next query sequence
                    all_count.append(count)
                    query_name = hsp[0]
                    count = 1
            all_count.append(count) # save count of last record

    return all_count, all_loc

def BLAST_seq(s_raw, db, mode='rough', thread=20, minus=True):
    '''
    s_raw: 要评估的引物
    db
    mode: chosen('precise', 'rough')， 参考olivar的设计，precise类似primer-blast，考虑3'端的情况；rough只要比对上了就计数
    thread: 线程数
    minus: 默认采用简化模式，即non_target包含了引物的设计区域，因此blast的结果一定包含该位置，所以-1 则为非特异性比对的情况
    '''
    tmp_id = generate_random_string()
    blast_fa = f'{tmp_id}.fasta'
    blast_out = f'{tmp_id}_blast.out'
    runNCBI(s_raw, db, mode, thread, blast_fa, blast_out)
    all_count, all_loc = parseBlast(blast_out, mode)
    os.system(f'rm {blast_out} {blast_fa}')
    return all_count[0] - 1 if minus else all_count[0]