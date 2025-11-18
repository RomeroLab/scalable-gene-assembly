"""Get sequence counts for FACS screen of engGFP library A"""

import re
import os
from os.path import basename, splitext, join
from tqdm import tqdm

import pandas as pd
from Bio import SeqIO

# define file paths
LIB_DIR = './processed_reads/kyang_facs4/library/classified_seqs'
NEG_DIR = './processed_reads/kyang_facs4/negatives/classified_seqs'
LIB_SEQS_PATH = '../../data/gfp_library_2023-03-30.csv'
NEG_SEQS_PATH = '../../data/fastas/kyang_negatives.fasta'

CLASSIFIED_SEQS_FILES = [
    'syngfp_rep1_GFP1.csv',
    'syngfp_rep1_GFP2.csv',
    'syngfp_rep1_GFP3.csv',
    'syngfp_rep1_GFP4.csv',
    'syngfp_rep1_GFP5.csv',
    'syngfp_rep1_N1.csv',
    'syngfp_rep1_N2.csv',
    'syngfp_rep1_NEG.csv',
    'syngfp_rep1_PreSort.csv',

    'syngfp_rep2_GFP1.csv',
    'syngfp_rep2_GFP2.csv',
    'syngfp_rep2_GFP3.csv',
    'syngfp_rep2_GFP4.csv',
    'syngfp_rep2_GFP5.csv',
    'syngfp_rep2_N1.csv',
    'syngfp_rep2_N2.csv',
    'syngfp_rep2_NEG.csv',
    'syngfp_rep2_PreSort.csv'
]


# get sequence IDs in engGFP library
lib = pd.read_csv(LIB_SEQS_PATH, index_col=0)
lib['kyang_lib'] = list(map(lambda x: x.split('_')[-1] in map(str, range(500)), lib.seq_id))
lib['uniprot_lib'] = list(map(lambda x: x.split('_')[-1] not in map(str, range(500)), lib.seq_id))
lib = lib[lib.kyang_lib].copy()

# define library and negative sequences
lib_seqs = lib.seq_id.tolist()
neg_seqs = [r.id for r in SeqIO.parse(NEG_SEQS_PATH, 'fasta')]


def filter_reads(df, closest_mut_thresh: int = 2):
    """Filter sequence based on quality of match to library sequence."""

    tdf = df.copy()
    # fillna closest mut with 1000
    tdf.closest_mut = tdf.closest_mut.fillna(1000)

    # fillna obs_mutations with correct
    tdf.obs_mutations = tdf.obs_mutations.fillna('correct')

    # filter out sequences with unobsered mutation at observed position
    # and anything with a mutation 2 positions away from known mutated position
    tdf = tdf[(tdf.closest_mut > closest_mut_thresh) & (~tdf.um_at_op)]

    return tdf


def get_sequence_counts(df):
    """Get sequence counts for each library sequence."""

    d = {}
    for seq in df['query'].unique():
        d[seq] = df[df['query'] == seq].obs_mutations.tolist().count('correct')

    return d


# lib index should start with all library members - filter for just Kevin's later
lib_cnts = pd.DataFrame(index=lib_seqs + ['wt_gfp'])
lib_cnts.index.name = 'seq_id'
lib_files = [join(LIB_DIR, f) for f in CLASSIFIED_SEQS_FILES]

for file in tqdm(lib_files, total=len(lib_files), ncols=100):
    _, rep, gate = splitext(basename(file))[0].split('_')
    lib_cnts["_".join([rep, gate])] = pd.Series(get_sequence_counts(filter_reads(pd.read_csv(file))), name='seq_id')


neg_cnts = pd.DataFrame(index=neg_seqs)
neg_cnts.index.name = 'seq_id'
neg_files = [join(NEG_DIR, f) for f in CLASSIFIED_SEQS_FILES]

for file in tqdm(neg_files, total=len(neg_files), ncols=100):
    _, rep, gate = splitext(basename(file))[0].split('_')
    neg_cnts["_".join([rep, gate])] = pd.Series(get_sequence_counts(filter_reads(pd.read_csv(file))), name='seq_id')

kyang_cnts = pd.concat([lib_cnts, neg_cnts])

# rename columns to be all lowercase
kyang_cnts = kyang_cnts.rename(columns={c:c.lower() for c in kyang_cnts.columns})

kyang_cnts.to_csv('facs4_engGFP_read_counts.csv')
