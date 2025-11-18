from os.path import join
import pandas as pd
import numpy as np
from tqdm import tqdm

data_dir = "data"
bc_df = pd.read_csv('../../data/2024-08-29_barcodes.csv', index_col=0)
bc_df.set_index('bc_id', inplace=True)


df = pd.read_csv(join(data_dir, 'uniques_all_barcode_hits.txt'), delimiter='\t', names=['fasta_id','bc_id','aln_start','aln_end','alnlen','read_len','mismatches','diffs'])

for index, row in tqdm(df.iterrows(), ncols=100, total=len(df)):
    read_id, size = row.fasta_id[:-1].split(';')
    size = int(size[5:])

    df.loc[index, 'read_id'] = read_id
    df.loc[index, 'counts'] = size

df['counts'] = df.counts.astype(int)
df.set_index('read_id', inplace=True)

def is_contiguous(tdf) -> bool:
    nflanking_ggsites = 2
    nfragment_ggsites = len(tdf) - 1

    alignment_coverage = tdf.iloc[0].read_len - tdf.alnlen.sum() - (nflanking_ggsites + nfragment_ggsites)*4

    return -2 <= alignment_coverage <= 2

def is_correct_assembly(hit_df, bc_df=bc_df):        
    hit_df = hit_df.sort_values(by='aln_start', ascending=True)

    assembly_code = "|".join(map(str, hit_df.bc_id.tolist()))
    single_gene = bc_df.loc[hit_df.bc_id.tolist()].gene_id.unique().size == 1
    single_pool = bc_df.loc[hit_df.bc_id.tolist()].trial_id.unique().size == 1

    if single_gene and len(hit_df) == 2:  # assembly is correct only if barcodes are in correct order
        bc1 = hit_df.bc_id.iloc[0]
        bc2 = hit_df.bc_id.iloc[1]
        correct_assembly = (bc_df.loc[bc1].bc_index == 'barcode_a') and (bc_df.loc[bc2].bc_index == 'barcode_b')
    else:
        correct_assembly = False

    return {
        'correct_assembly':correct_assembly,
        'assembly_code':assembly_code,
        'single_gene':single_gene,
        'single_pool':single_pool,
    }


hits = []
mismatch_threshold = 3

fdf = df[df.mismatches <= mismatch_threshold]

for uniq in tqdm(df.index.unique(), ncols=100, total=df.index.unique().size):
    tdf = df.loc[uniq]

    if issubclass(pd.Series, type(tdf)):
        tdf = pd.DataFrame(tdf).T

    # determine if assembly is correct
    correct_assembly = is_correct_assembly(tdf)

    # determine if read has contiugous assignment
    contiguous = is_contiguous(tdf)

    hits.append({'read_id':uniq, 'counts':tdf.counts.unique()[0], 'contiguous':contiguous, 'total_mismatches':tdf.mismatches.sum()} | is_correct_assembly(tdf))


hits = pd.DataFrame.from_dict(hits)


######## keep hits DF with all assembly_code occurrances ########
# add in mismatch information for each read_id. Also, we are going to keep all assembly codes
hits.set_index('read_id', drop=False, inplace=True)
hits['read_len'] = df[~df.index.duplicated(keep='first')].read_len

# reset hits index
hits.reset_index(drop=True, inplace=True)


######## produce hit output with read counts grouped by assembly_code ########
uhits = hits.drop_duplicates('assembly_code').loc[:,['assembly_code', 'counts', 'correct_assembly', 'single_gene', 'single_pool', 'contiguous']].copy()
uhits.set_index('assembly_code', inplace=True)

counts_threshold = 1

tdf = hits.set_index('assembly_code').copy()
tdf = tdf[tdf.counts >= counts_threshold]
for index, row in tqdm(uhits.iterrows(), ncols=100, total=len(uhits)):
    uhits.loc[index, 'counts'] = tdf.loc[index].counts.sum()

    if row.correct_assembly:
        bc1, bc2 = list(map(int, row.name.split('|')))
        if bc_df.loc[[bc1,bc2]].gene_id.unique().size == 1:
            uhits.loc[index, 'assembly_code'] = bc_df.loc[bc1].gene_id

uhits.rename(columns={'assembly_code':'gene_id'}, inplace=True)

uhits.to_csv('output/2024-09-19_unique_assemblies.csv')
hits.to_csv('output/2024-09-19_unique_reads.csv')
