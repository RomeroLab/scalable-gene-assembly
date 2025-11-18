"""Get read counts from jscan data."""

import pandas as pd
import numpy as np
from tqdm import tqdm

from Bio.Seq import Seq


# files
BARCODES_PATH = '../../data/2024-08-29_barcodes.csv'
JSCAN_COUNTS_PATH = './output/2024-09-19_unique_assemblies.csv'
# lig_freq_file = '/Users/chase/Documents/lab/chase_f/rsite_design/data/ligation_data/FileS04_T4_18h_37C.csv'
# jscan_genes = '/Users/chase/Documents/lab/scalable_gene_assembly/scan_assembly_parameters/2024-05-22_nggsite_scan_genes.csv'
# search_db_output = '2024-09-10_barcode_hits.csv'

# load barcode hit files
df = pd.read_csv(JSCAN_COUNTS_PATH, index_col=0)

# load data for gene and trial IDs.
bc_df = pd.read_csv(BARCODES_PATH, index_col=0)
bc_df.set_index('bc_id', inplace=True)

# add trial ID for correct assemblies and incorrect assemblies with gene fragments from a single pool.
df = df.reset_index().set_index('gene_id')
df['trial_id'] = bc_df.drop_duplicates('gene_id').set_index('gene_id').trial_id
df = df.reset_index()

for index, row in tqdm(df.iterrows(), total=len(df), ncols=100, leave=False):
    if row.single_pool:
        bcs = list(map(int, row.assembly_code.split('|')))
        trial_id = bc_df.loc[bcs].trial_id.unique()[0]
        df.loc[index, 'trial_id'] = trial_id
