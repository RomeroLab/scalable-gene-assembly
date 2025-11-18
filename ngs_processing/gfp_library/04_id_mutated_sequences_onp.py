from os.path import splitext, join, basename, exists
from os import makedirs, listdir
from typing import Union
import pandas as pd
from jsonargparse import CLI
import numpy as np
from csv import DictWriter
from tqdm import tqdm

from pysam import AlignmentFile


from Bio import SeqIO
from tqdm import tqdm


def get_mutations(read, mutations: pd.DataFrame) -> Union[pd.DataFrame, None]:
    mutations = mutations.reset_index(inplace=False).copy()
    muts = []
    mutated_positions = mutations[np.any(mutations == True, axis=1)].index
    for read_pos, query_pos in read.get_aligned_pairs():
        if (read_pos is not None) and (query_pos is not None):
            # determine if mutated position
            if read.seq[read_pos] != mutations.reference.iloc[query_pos]:
            # if query_pos in mutated_positions:
                observed_mutation = mutations.iloc[query_pos, mutations.columns.tolist().index(read.seq[read_pos])]
                observed_position = query_pos in mutated_positions
                closest_mut = np.abs((np.array(mutated_positions) - query_pos)).min()
                muts.append({'pos':query_pos, 'reference':mutations.loc[query_pos, 'reference'], 'read_bp':read.seq[read_pos], 'qscore':read.query_qualities[read_pos], 'obs_m':observed_mutation, 'obs_p':observed_position, 'closest_mut':closest_mut})

    if len(muts) > 0:
        return pd.DataFrame.from_dict(muts)
    else:
        return None

def main(
    input_dir: str,
    mutations_dir: str,
    output_dir: str = 'read_files/classified_seqs',
    flanked_ref_fasta: str = 'ref_fastas/gfp_library_flanked.fasta',
    alignments_dir: str = 'read_files/alignments'
):

    # create output directory and file
    if not exists(output_dir):
        makedirs(output_dir)
    
    # ref_seqs: dict = {r.id:str(r.seq) for r in SeqIO.parse(flanked_ref_fasta, 'fasta')}
    filtered_read_files = [join(input_dir, f) for f in listdir(input_dir) if f.endswith('csv')]
    for fread_file in filtered_read_files:
        sample = splitext(basename(fread_file))[0]

        # writer header
        output_file = join(output_dir, sample+'.csv')
        fieldnames = list(['read_id', 'query', 'correct', 'synonymous', 'missense', 'bad_qscore', 'um_at_op', 'closest_mut', 'obs_mutations'])
        with open(output_file, 'w', newline='', encoding='UTF-8') as f:
            writer = DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()



        freads = pd.read_csv(fread_file, usecols=['read_id','query'])
        freads.set_index('read_id', inplace=True)


        # loop through
        print(f'Classifying reads for {sample}')
        for read in tqdm(AlignmentFile(join(alignments_dir, sample+'.aln.bam'))):

            if (read.query_name in freads.index) and (freads.loc[read.query_name]['query'] == read.reference_name):

                try:
                    seq_mutations_dir = join(mutations_dir, read.reference_name)
                    mut_df = pd.read_csv(join(seq_mutations_dir, 'mutations.csv'))
                    miss_df = pd.read_csv(join(seq_mutations_dir, 'missense_mutations.csv'))

                    mutations = get_mutations(read, mut_df)
                    correct = True
                    synonymous = False
                    missense = False
                    bad_qscore = False
                    um_at_op = False
                    closest_mut = np.nan
                    obs_mutations = 'correct'

                    if mutations is not None:
                        # determine if we have bad qscores
                        correct = False
                        bad_qscore = np.any(mutations.qscore.to_numpy() < 25)
                        missense = np.any(np.array([miss_df.loc[p, m] for p, m in zip(mutations.pos, mutations.read_bp)]) == True)
                        synonymous_mutations = np.any(np.array([mut_df.loc[p, m] for p, m in zip(mutations.pos, mutations.read_bp)]) == True)
                        synonymous = (not missense) and synonymous_mutations

                        # determine if there is an unobserved mutation at a mutated position
                        um_at_op = len(mutations[~mutations.obs_m & mutations.obs_p]) > 0
                        closest_mut = [d for d in mutations.closest_mut if d != 0]
                        if len(closest_mut) > 0:
                            closest_mut = min(closest_mut)
                        else:
                            closest_mut = np.nan

                        obs_mutations = "|".join(f'{row.pos}{row.read_bp}' for _, row in mutations[mutations.obs_m].iterrows())

                    # write results to CSV
                    with open(output_file, 'a', newline='', encoding='UTF-8') as f:
                        writer = DictWriter(f, fieldnames=fieldnames)
                        writer.writerow({
                            'read_id':read.query_name,
                            'query':read.reference_name,
                            'correct':correct,
                            'synonymous':synonymous,
                            'missense':missense,
                            'bad_qscore':bad_qscore,
                            'um_at_op': um_at_op,
                            'closest_mut':closest_mut,
                            'obs_mutations':obs_mutations
                        })
                    
                except FileNotFoundError:
                    with open(join(output_dir, 'orphan_seqs.txt'), 'a', encoding='UTF-8') as f:
                        f.write(f'{read.query_name},{sample},{read.reference_name}\n')

if __name__ == "__main__":
    CLI(main, as_positional=False)
