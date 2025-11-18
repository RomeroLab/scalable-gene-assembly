from os.path import join, exists
from os import listdir, makedirs
from tqdm import tqdm

from jsonargparse import CLI

import pandas as pd




LIBRARIES: dict = {
    'lib1':['a','b','c','d','e'],
    'lib2':['b','c'],
}


def filter_reads(row: pd.Series) -> bool:
    """Filter dataframe for reads that are flanked by forward and reverse
    cassettes"""

    flanks = [row.upstream_bc[1:], row.downstream_bc[1:]]
    return ('for' in flanks) and ('rev' in flanks)


def filter_cassettes(cassette, experiment_cassettes):
    return cassette in experiment_cassettes


def main(data_dir: str, output_dir: str):

    # make output directory if it does not already exist
    if not exists(output_dir):
        makedirs(output_dir)

    for lib in LIBRARIES:
        # initialize read_stats as 0
        cassette_assignments = {k:0 for k in LIBRARIES[lib]+['unassigned']}
        # these are kept reads from cassette assignments
        kept_reads_cnts = {k:0 for k in LIBRARIES[lib]+['unassigned']}

        # file_count = 0
        print(f'Processing {lib}')
        for f in tqdm([file for file in listdir(data_dir) if file.startswith(lib)], ncols=70):
            df = pd.read_csv(join(data_dir, f), index_col=0)
            df['cassette'] = df.cassette.fillna('unassigned')

            # filter for cassettes in experiment
            df = df[df.cassette.apply(filter_cassettes, experiment_cassettes=list(cassette_assignments.keys()))]

            for group, gdf in df.groupby('cassette'):
                # add stats
                cassette_assignments[group] += gdf.shape[0]

                # save all data
                file_path = join(output_dir, f'{lib}_{group}.csv')
                gdf.to_csv(file_path, mode='a', header = not exists(file_path))

                if group != 'unassigned':
                    # save just yiour read_ids
                    file_path = join(output_dir, f'{lib}_{group}_reads.txt')
                    freads = gdf[gdf.apply(filter_reads, axis=1)]
                    kept_reads_cnts[group] += freads.shape[0]

                    freads.reset_index().read_id.to_csv(
                        file_path,
                        mode='a',
                        header=False,
                        index=False,
                        sep='\n'
                    )

        cassette_assignments = pd.Series(cassette_assignments, name='assigned')
        kept_reads_cnts = pd.Series(kept_reads_cnts, name='filtered')
        pd.concat(
            [cassette_assignments,kept_reads_cnts],
            axis=1
        ).to_csv(join(output_dir, f'{lib}_read_stats.csv'))
        
    for lib in LIBRARIES:
        for group in LIBRARIES[lib]:
            read_len_stats = pd.read_csv(join(output_dir, f'{lib}_{group}.csv'))
            read_len_stats.groupby('cassette').read_len.describe().to_csv(join(output_dir, f'{lib}_{group}_read_lens.csv'))

if __name__ == "__main__":
    CLI(main)
