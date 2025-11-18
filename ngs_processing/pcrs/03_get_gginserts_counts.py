from os.path import join
from tqdm import tqdm

import pandas as pd
import numpy as np


OUTPUT_DIR = 'output'
INPUT_FILE = 'uniques_all_GGInsert_hits.txt'
OUTPUT_FILE = 'gginserts_counts.csv'


data_fields = [
    'fasta_id',
    'oligo_id',
    'qlor',
    'qhir',
    'aln_len',
    'read_len',
    'mismatches',
    'diffs',
    'qstrand',
    'sequence',
    'trowdots'
]

keep_fields = [
    'oligo_id',
    'read_len',
    'counts',
    'mismatches',
    'ggsite_error',
    'bsai_error'
]

def get_size(fid: str):
    return int(fid.split('=')[1][:-1])

def get_id(fid: str):
    return fid.split('=')[0][:-5]

ggi = pd.read_csv(join(OUTPUT_DIR, INPUT_FILE), delimiter='\t', names=data_fields)

# first get size
ggi['size'] = [get_size(f) for f in ggi.fasta_id]
ggi['read_id'] = [get_id(f) for f in ggi.fasta_id]

print(f"Fraction of reads that are 47 nuceotide alignments: {(ggi[ggi.aln_len == 47]['size'].sum() / ggi['size'].sum())*100:.2f}%")

ggi = ggi[ggi.aln_len == 47].copy()

# then get counts for unique sequences by summing size across unique sequences - this
# ensures that counts for the same sequence are counted for the + and - strand
ggi.set_index('sequence', inplace=True)
ggi['counts'] = ggi.groupby('sequence')['size'].sum()
ggi.reset_index(inplace=True)

# get rid of duplicate sequences
ggi = ggi.drop_duplicates(subset='sequence', keep='first', ignore_index=False)[['read_id', 'oligo_id', 'aln_len', 'read_len', 'counts', 'sequence', 'trowdots', 'mismatches']].copy()

print(f"Fraction of reads with < 10 counts: {(ggi[ggi['counts'] < 10].counts.sum() / ggi.counts.sum())*100:.2f}%")
ggi = ggi[ggi.counts >= 10].copy()
ggi.reset_index(inplace=True, drop=True)

# get positions of mutations
read_idx, mm_idx = zip(
    *np.argwhere(np.vstack([np.array(list(trow)) for trow in ggi.trowdots]) != '.')
)

# if mutations are in the ggsite or bsai binding site, indicate that
ggi['ggsite_error'] = False
ggi['bsai_error'] = False

bsai_range = [0,1,2,3,4,5,47,46,45,44,43,42]
ggsite_range = [7,8,9,10,40,39,38,37]

for ri, mi in tqdm(zip(read_idx, mm_idx)):
    if mi in bsai_range:
        ggi.loc[ri, 'bsai_error'] = True
    elif mi in ggsite_range:
        ggi.loc[ri, 'ggsite_error'] = True

ggi[keep_fields].to_csv(join(OUTPUT_DIR, OUTPUT_FILE))
