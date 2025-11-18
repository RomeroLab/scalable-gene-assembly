from tqdm import tqdm
from itertools import chain

import pandas as pd
import numpy as np


# get sequence IDs used in library
lib_seqs = pd.read_csv('../../data/gfp_library_2023-03-30.csv', index_col=0)
lib_seqs.set_index('seq_id', inplace=True)

designed_seqs = lib_seqs.index.tolist() + ['wt_gfp']


## PACBIO DATA
libs = {
    'f1_r1':'processed_reads/uniprot_facs1/library/classified_seqs/uniprot_rep1_presort.csv',
    'f1_r2':'processed_reads/uniprot_facs1/library/classified_seqs/uniprot_rep2_presort.csv',

    'f4_r1':'processed_reads/kyang_facs4/library/classified_seqs/syngfp_rep1_presort.csv',
    'f4_r2':'processed_reads/kyang_facs4/library/classified_seqs/syngfp_rep2_presort.csv',

    'f5_r1':'processed_reads/kyang_facs5/library/classified_seqs/syngfp_assembly2_rep1_presort.csv',
    'f5_r2':'processed_reads/kyang_facs5/library/classified_seqs/syngfp_assembly2_rep2_presort.csv',
}

# nan sequences - these are sequences that have mutations that aren't recorded as single point mutations
# use this to confirm that these mutations have poor sequence quality, otherwise your filtering would have
# identified them as SNPs.
nan_sequences = {}

# store sequence counts for all variants by experiment to combine into a dataframe later
# these also include reads with mutations.
scounts = {}


for exp, file in tqdm(libs.items()):
    df = pd.read_csv(file)
    df.rename(columns={'query':'seq_id'}, inplace=True)

    df['seq_var'] = [
        f'{row.seq_id}_{row.obs_mutations}' if row.obs_mutations != 'correct' else row.seq_id for _, row in df.iterrows()
    ]

    # remove anything with a nan mutation
    nan_sequences[exp] = df[df.seq_var.str.contains('nan')].read_id.tolist()
    df = df[~df.seq_var.str.contains('nan')].copy()

    # remove anything with an unobserved mutation at an observed position
    df = df[~df.um_at_op].copy()

    # get sequence counts for all variants
    scounts[exp] = tuple(zip(*np.unique(df.seq_var.to_numpy(), return_counts=True)))


all_seq_vars = list(set(chain(*[map(lambda x: x[0], l) for l in list(scounts.values())])))
seq_counts = pd.DataFrame(index=all_seq_vars)
for exp, data in scounts.items():
    seq_counts[exp] = pd.Series(data=dict(data))


# normalize counts to 100k by experiment
norm_counts = ((seq_counts / seq_counts.sum())*100000).rename(columns={exp:f'{exp}_norm' for exp in seq_counts.columns})
# seq_counts = pd.concat([seq_counts, norm_counts], axis=1)

# identify sequences that were designed
seq_counts['designed'] = [index in designed_seqs for index, _ in seq_counts.iterrows()]

# get sequence abundance as fold change from minimum sequence
xfold_min = (seq_counts / seq_counts[seq_counts.designed].min()).rename(columns={exp:f'{exp}_min_xfold' for exp in seq_counts.columns})

xfold_med = (seq_counts / seq_counts[seq_counts.designed].median()).rename(columns={exp:f'{exp}_med_xfold' for exp in seq_counts.columns})
seq_counts = pd.concat([seq_counts, xfold_min, xfold_med, norm_counts], axis=1)

# reset designed column since above xfold operation will mess it up
seq_counts['designed'] = [index in designed_seqs for index, _ in seq_counts.iterrows()]
seq_counts['pool'] = lib_seqs.pool

# get rid of extraneous design columns
seq_counts.drop(columns=['designed_med_xfold', 'designed_min_xfold'], inplace=True)

seq_counts.to_csv('pacbio_counts.csv')
