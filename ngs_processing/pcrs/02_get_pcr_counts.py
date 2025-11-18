from os.path import join

import pandas as pd
import numpy as np

import matplotlib.pyplot as plt

data_file = 'output/uniques_all_barcode_hits.txt'
bc_file = '../../data/2024-08-29_barcodes.csv'

# load expected sequences
bc_df = pd.read_csv(bc_file, index_col=0)
bc_df.trial_id = bc_df.trial_id.astype(int)
bc_df.gene_id = bc_df.gene_id.astype(str)
bc_df['gene_id'] = [f'j_{row.gene_id}' if row.nfrags == 2 else row.gene_id for _, row in bc_df.iterrows()]
bc_df['gene_id'] = [f'f_{row.gene_id}' if row.nfrags > 2 else row.gene_id for _, row in bc_df.iterrows()]


# load sequencing reads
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

df = pd.read_csv(data_file, delimiter='\t', names=data_fields)


def get_size(fid: str):
    return int(fid.split('=')[1][:-1])

def get_id(fid: str):
    return fid.split('=')[0][:-5]


# first get size from 
df['size'] = [get_size(f) for f in df.fasta_id]
df['read_id'] = [get_id(f) for f in df.fasta_id]

# then get counts for unique sequences by summing size across unique sequences - this
# ensures that counts for the same sequence are counted for the + and - strand
df.set_index('sequence', inplace=True)
df['counts'] = df.groupby('sequence')['size'].sum()
df.reset_index(inplace=True)

# get rid of duplicate sequence entries - necessary because sequences are present in + and - direction
df = df.drop_duplicates(subset='sequence', keep='first')[['read_id', 'oligo_id', 'aln_len', 'read_len', 'counts', 'sequence', 'trowdots', 'mismatches']].copy()

# define things that are designs and things that are synthesis errors
df['design'] = df.mismatches == 0
df['error'] = ~df.design

# for subsequent analyses, we remove anything with fewer than 10 counts because we want to make sure our
# observations are real
raw_ncnts = df['counts'].sum()
raw_nreads = df.shape[0]

reads_lt_10 = df[df['counts'] < 10].shape[0]
counts_lt_10 = df[df['counts'] < 10]['counts'].sum()

print(f"Reads with < 10 counts: {(reads_lt_10/raw_nreads)*100:.2f}%")
print(f"Fraction of counts beloning to reads with < 10 counts: {(counts_lt_10/raw_ncnts)*100:.2f}%")

# remove reads with fewer than 10 counts
df = df[df['counts'] >= 10].copy()


# we also remove anything that isn't 120 nucleotides in length
df = df[df.read_len == 120]

# for each oligo, get the number of counts that are correct and the total counts
df.set_index('oligo_id', drop=True, inplace=True)
df['oligo_counts_total'] = df.groupby('oligo_id')['counts'].sum()
df['oligo_counts_correct'] = df[df.design].counts
df.reset_index(inplace=True)

cnts_data = df[df.design].copy()
# define trial_id based on gene_id
# define gene_id from oligo_id
cnts_data['gene_id'] = ['_'.join(oid.split('_')[:2]) for oid in cnts_data.oligo_id]
cnts_data.set_index('gene_id', drop=False, inplace=True)

# define trial_id based on gene_id
cnts_data['trial_id'] = bc_df.drop_duplicates('gene_id').set_index('gene_id').trial_id

cnts_data.set_index('oligo_id', drop=True, inplace=True)


# save data
cnts_data[['oligo_counts_total','oligo_counts_correct','gene_id','trial_id']].to_csv('output/2024-12-26_pcr_counts.csv')
