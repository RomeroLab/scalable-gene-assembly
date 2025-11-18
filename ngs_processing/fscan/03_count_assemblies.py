from os import listdir, mkdir
from os.path import join, isdir
from tqdm import tqdm
from yaml import safe_load, safe_dump

import pandas as pd
import numpy as np

data_dir = 'output'
output_dir = 'output_files'

# make output_dir if it doesn't exist
if not isdir(output_dir):
    mkdir(output_dir)

counts: dict = {}
unique_assemblies = None

files = [x for x in listdir(data_dir) if x.startswith('evalreads')]
for file in tqdm(files, total=len(files), ncols=100):
    df = pd.read_csv(join(data_dir, file), index_col=0)
    df = df[df.contiguous].copy()

    acodes, cnts = np.unique(df.assembly_code.to_numpy(), return_counts=True)

    if unique_assemblies is not None:
        unique_assemblies = pd.concat([unique_assemblies, df], ignore_index=True).drop_duplicates(subset='assembly_code', keep='first')
    else:
        unique_assemblies = df.drop_duplicates(subset='assembly_code', keep='first')

    for ac, cnt in zip(acodes, cnts):
        if ac not in counts:
            counts[ac] = cnt
        else:
            counts[ac] += cnt


#unique_assemblies = pd.DataFrame.from_records(unique_assemblies)
unique_assemblies = unique_assemblies.set_index('assembly_code', inplace=False).copy()

# add in number of times assembly is observed across all reads
for acode, cnt in counts.items():
    unique_assemblies.loc[acode, 'counts'] = cnt

unique_assemblies.to_csv(join(output_dir, '2024-09-17_fscan_assemblies.csv'))

# consolidate statistics files
stat_files = [x for x in listdir(data_dir) if x.endswith('yml')]
stats = []
for file in stat_files:
    with open(join(data_dir, file), 'r', encoding='UTF-8') as f:
        stats.append(safe_load(f))

stats = pd.DataFrame.from_dict(stats)
with open(join(output_dir, '2024-09-17_fscan_stats.yml'), 'w', encoding='UTF-8') as f:
    safe_dump(stats.sum().to_dict(), f, default_flow_style=False)
