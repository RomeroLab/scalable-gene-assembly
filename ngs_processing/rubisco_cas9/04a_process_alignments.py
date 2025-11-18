from pysam import AlignmentFile
import regex as re

import pandas as pd
from Bio.Seq import Seq
from Bio import SeqIO

from os.path import join, exists
from os import makedirs, listdir
from tqdm import tqdm

from more_itertools import batched
from jsonargparse import CLI


MAX_FLANK_SIZE = 24  # 20 bp primer and 4 bp overhang
CIGAR_CODES = {
    7:'match',
    8:'mismatch',
    1:'insertion',
    2:'deletion',
    4:'substitution'
}

def get_upstream_flank(cigar: str) -> int:
    m = re.match('[0-9]*(?=S)', cigar)

    if m is not None:
        return int(m.group())
    else:
        return 0
    
def get_downstream_flank(cigar: str) -> int:
    m = re.search('[0-9]*(?=S$)', cigar)

    if m is not None:
        return int(m.group())
    else:
        return 0

def parse_cigarstring(cigar: tuple):
    parsed_cigar = {k:0 for _,k in CIGAR_CODES.items()}

    for code, n in cigar:
        code_hr = CIGAR_CODES[code]
        parsed_cigar[code_hr] += n

    return parsed_cigar

def parse_ref_id(ref_id: str) -> dict:

    return dict(map(
        lambda x: tuple(x.split('=')),
        ref_id.split('|')
    ))

def classify_aa_seqs(qseq, rseq):
    mutations = []

    for i, (qaa, raa) in enumerate(zip(qseq, rseq)):
        if qaa != raa:
            mutations.append(f'{raa}{i+1}{qaa}')
    
    if len(mutations) == 0:
        return 'WT'
    else:
        return "|".join(mutations)
    
def load_ref_seqs(fasta: str) -> pd.DataFrame:
    ref_seqs = []

    for rec in SeqIO.parse(fasta,'fasta'):
        d = parse_ref_id(rec.id)
        d['codon_seq'] = str(rec.seq)
        d['aa_seq'] = str(rec.seq.translate())
        d['fasta_id'] = rec.id
        ref_seqs.append(d)

    ref_seqs = pd.DataFrame.from_dict(ref_seqs)

    ref_seqs.set_index(
        ['library','pool_id','gene_id'],
        inplace=True
    )

    return ref_seqs

def main(ref_fasta: str, aln_dir: str = 'alignments', output_dir: str = 'parsed_alignments'):

    if not exists(output_dir):
        makedirs(output_dir)

    ref_seqs = load_ref_seqs(ref_fasta)
    
    for file in tqdm(listdir(aln_dir), desc='Alignments', ncols=70):

        # set up file paths
        file_path = join(aln_dir, file)
        file_handle = file.partition('.')[0]
        output_file = join(output_dir, f'{file_handle}.csv')

        # load bamfile
        bamfile = AlignmentFile(file_path, check_sq=False)
        for rec_batch in tqdm(batched(bamfile, n=10000), desc=file_handle, leave=False):
            df = []
            for rec in rec_batch:

                d = (
                    parse_ref_id(rec.reference_name) |
                    {'read_id':rec.query_name, 'cigar':rec.cigarstring} |
                    parse_cigarstring(rec.cigar)
                )

                # get flanks
                d['upstream_flank'] = get_upstream_flank(d['cigar'])
                d['downstream_flank'] = get_downstream_flank(d['cigar'])

                # add query coverage data
                d['q_len'] = rec.query_length
                d['qaln_len'] = rec.query_alignment_length
                # d['ref_len'] = rec.reference_length
                d['ref_len'] = len(ref_seqs.set_index('fasta_id').loc[rec.reference_name, 'codon_seq'])
                d['min_qscore'] = min(rec.query_alignment_qualities)

                # add if target is sequence perfect
                d['sequence_perfect'] = (rec.query_alignment_sequence == ref_seqs.set_index('fasta_id').loc[rec.reference_name, 'codon_seq'])


                # translate sequence only there are proper flanks and no indels
                if ((d['upstream_flank'] <= MAX_FLANK_SIZE) &
                    (d['downstream_flank'] <= MAX_FLANK_SIZE) &
                    (d['qaln_len'] == d['ref_len'])):

                    # d['aa_seq'] = str(Seq(rec.query_alignment_sequence).translate())
                    query_aa_seq = str(Seq(rec.query_alignment_sequence).translate())
                    reference_aa_seq = ref_seqs.set_index('fasta_id').loc[rec.reference_name, 'aa_seq']
                    
                    # compare to WT seq
                    d['premature_stop'] = len(query_aa_seq) < len(reference_aa_seq)
                    d['mutants'] = classify_aa_seqs(query_aa_seq, reference_aa_seq)
                
                df.append(d)

            df = pd.DataFrame.from_dict(df)
            df.set_index(
                ['library','pool_id','gene_id'],
                inplace=True
            )

            # I checked this
            df.to_csv(
                output_file,
                mode='a',
                header= not exists(output_file),
                index=True
            )

if __name__ == "__main__":
    CLI(main)
