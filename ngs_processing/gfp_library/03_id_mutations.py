from os.path import join, isdir, basename, splitext
from os import makedirs, listdir, remove
from shutil import copytree
from subprocess import run
from tqdm import tqdm
from typing import Iterable
import re
import yaml

import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from Bio import SeqIO
from Bio.Seq import Seq
from pysam import AlignmentFile

from jsonargparse import CLI


FILTERED_PACBIO_READS = {
    'facs1': [
        'uniprot_rep1_presort.csv',
        'uniprot_rep2_presort.csv'
    ],
    'facs4': [
        'syngfp_rep1_presort.csv',
        'syngfp_rep2_presort.csv'
    ],
    'facs5': [
        'syngfp_assembly2_rep1_presort.csv',
        'syngfp_assembly2_rep2_presort.csv'
    ]
}

PACBIO_ALIGNMENTS = {
    'facs1': [
        'uniprot_rep1_presort.aln.bam',
        'uniprot_rep2_presort.aln.bam'
    ],
    'facs4': [
        'syngfp_rep1_presort.aln.bam',
        'syngfp_rep2_presort.aln.bam'
    ],
    'facs5': [
        'syngfp_assembly2_rep1_presort.aln.bam',
        'syngfp_assembly2_rep2_presort.aln.bam'
    ]
}


def retrieve_library_seq(seq_id, reference_fasta: str = 'ref_fastas/gfp_library_flanked.fasta'):
    """Get sequence from fasta for given `seq_id`."""

    for rec in SeqIO.parse(reference_fasta, 'fasta'):
        if rec.id == seq_id:
            seq = str(rec.seq)

    return seq

def subproc_ls(pattern: str) -> list[str]:
    """Use subprocess to list directory contents matching `pattern`."""

    return run(
        f'ls {pattern}',
        shell=True,
        capture_output=True,
        encoding='UTF-8',
        check=True
    ).stdout.strip().split('\n')

def retrieve_basecounts(alignment_file, flanked_ref_sequence):
    """Return basecounts at each position where quality score is above 80."""

    bp_idx: dict = dict(zip('ATGC', range(4)))
    qual_thresh: int = 80
    base_counts = np.zeros((len(flanked_ref_sequence), len(bp_idx)))

    for read in tqdm(AlignmentFile(alignment_file, check_sq=False, mode='rb'), leave=True):
        for read_pos, query_pos in read.get_aligned_pairs():
            if None not in [read_pos, query_pos]:
                if read.query_qualities[read_pos] >= qual_thresh:
                    bp = read.seq[read_pos]
                    # print(query_pos, bp_idx[bp])
                    base_counts[query_pos, bp_idx[bp]] += 1

    base_counts = pd.DataFrame(
        data=base_counts,
        columns=list(bp_idx.keys()),
        index=list(flanked_ref_sequence)
    )
    base_counts.index.name = 'reference'

    return base_counts

# determine if a mutation is a missense mutation. If yes, return True, otherwise False.
def is_missense(ref_seq, pos, base, offset):
    """Determine if mutation is missense."""

    if pos in range(offset, len(ref_seq)-offset):
        mutated_seq = ref_seq[:pos-offset]+base+ref_seq[pos-offset+1:]
        return str(Seq(ref_seq).translate()) != str(Seq(mutated_seq).translate())
    else:
        return False

def flank_offset(flanked_seq: str, unflanked_seq: str) -> int:
    """Determine index at which unflanked_seq starts in flanked_seq.
    This is used to determine if a mutation is missense since
    all alignments were made with a flanked sequence.
    """

    return re.search(unflanked_seq, flanked_seq).span()[0]


def retrieve_mut_df(base_counts: pd.DataFrame, mut_threshold) -> pd.DataFrame:
    base_counts = base_counts.copy()
    base_counts['pos'] = range(len(base_counts))
    bp_idx = {bp:i for i,bp in enumerate(base_counts.columns) if bp in 'ATGC-'}

    mut_df = pd.DataFrame(data=False, columns=base_counts.columns[:-1], index=base_counts.index, dtype=bool)

    for _, row in pd.melt(base_counts, id_vars=['pos'], value_vars=['A', 'T', 'G', 'C'], var_name='base', value_name='counts').sort_values('pos').iterrows():
        max_count = base_counts.iloc[row.pos, :-1].max()
        if (row.counts >= mut_threshold) and (row.counts != max_count):
            mut_df.iloc[row.pos, bp_idx[row.base]] = True
    
    return mut_df


def retrieve_missense_df(mut_df: pd.DataFrame, unflanked_ref_seq: str, offset: int) -> pd.DataFrame:
    """Determine which mismatches are missense."""

    mut_df = mut_df.copy()
    mut_df['pos'] = range(len(mut_df))
    bp_idx = {bp:i for i,bp in enumerate(mut_df.columns) if bp in 'ATGC-'}

    cols = [c for c in mut_df.columns if c in 'ATGC-']
    miss_df = pd.DataFrame(data=False, columns=cols, index=mut_df.index, dtype=bool)

    for _, row in pd.melt(mut_df, id_vars=['pos'], value_vars=cols, var_name='base', value_name='is_mut').sort_values('pos').iterrows():
        if row.is_mut:
            miss_df.iloc[row.pos, bp_idx[row.base]] = is_missense(unflanked_ref_seq, row.pos, row.base, offset)

    return miss_df

def retrieve_mut_info(reads, ref_seq, ref_seq_offset) -> pd.DataFrame:
    mut_quals: list = []

    for read in reads:
        for read_pos, query_pos in read.get_aligned_pairs():
            if (read_pos is not None) and (query_pos is not None) and (ref_seq_offset <= query_pos < (len(ref_seq) - ref_seq_offset)):
                if read.seq[read_pos] != ref_seq[query_pos]:
                    mut_quals.append({'mutation':f'{ref_seq[query_pos]}{query_pos}{read.seq[read_pos]}', 'qscore':read.query_qualities[read_pos]})
    mut_quals = pd.DataFrame.from_dict(mut_quals)
    print(mut_quals)
    # calculate abundance
    muts, cnts = np.unique(mut_quals.mutation.to_numpy(), return_counts=True)
    mut_quals.set_index('mutation', inplace=True)
    for m, c in zip(muts, cnts):
        mut_quals.loc[m, 'counts'] = c

    # sort by abundance
    mut_quals['mutation'] = mut_quals.index
    mut_quals.reset_index(drop=True, inplace=True)
    mut_quals.sort_values(['counts', 'mutation'], inplace=True)
    mut_quals.reset_index(inplace=True, drop=True)

    return mut_quals


def plot_mutation_qscores(reads: Iterable, ref_seq, ref_seq_offset, output_dir):
    plt.figure(figsize=(20,4))

    mut_quals = retrieve_mut_info(reads, ref_seq, ref_seq_offset)
    mut_quals.to_csv(join(output_dir, 'mut_quals.csv'))
    for i, c in enumerate(mut_quals.counts.unique()):
        sns.boxplot(x=i, y=mut_quals[mut_quals.counts == c].qscore.tolist())
        sns.stripplot(x=i, y=mut_quals[mut_quals.counts == c].qscore.tolist(), s=3, color='.8')

    plt.xticks(range(len(mut_quals.counts.unique())), [int(x) for x in mut_quals.counts.unique()])
    plt.xlabel('Mutation abundance', fontsize=12)
    plt.ylabel('Quality score', fontsize=12)
    plt.title('Quality scores for mutatated positions grouped by mutation abundance')
    plt.savefig(join(output_dir, 'mut_quals.png'), dpi=300)


def assess_sequence(read, flanked_reference_seq, mut_df, miss_df) -> dict:
    match_events = []
    synonymous_events = []
    missense_events = []
    mutations = []

    bp_idx = {bp:i for i,bp in enumerate(mut_df.columns) if bp in 'ATGC-'}

    for read_pos, query_pos in read.get_aligned_pairs():
        if (read_pos is not None) and (query_pos is not None):
            base = read.seq[read_pos]
            matching = flanked_reference_seq[query_pos] == read.seq[read_pos]

            if mut_df.iloc[query_pos, bp_idx[base]]:
                mutations.append({'pos':query_pos, 'bp':base})

            missense = miss_df.iloc[query_pos, bp_idx[base]]
            synonymous = (mut_df.iloc[query_pos, bp_idx[base]]) and (not missense)

            match_events.append(matching)
            synonymous_events.append(synonymous)
            missense_events.append(missense)

    nmutations = len(mutations)
    if nmutations > 0:
        mutations = pd.DataFrame.from_dict(mutations)
        mutations.sort_values(['pos','bp'], inplace=True)
        mutations = "|".join([f'{row.pos}{row.bp}' for _, row in mutations.iterrows()])
    else:
        mutations = None

    return {
        'correct': np.all(np.array(match_events) == True),
        'synonymous': np.any(np.array(synonymous_events) == True),
        'missense': np.any(np.array(missense_events) == True),
        'n_mutations': nmutations,
        'mutations':mutations
    }

def sequence_statistics(base_counts, mut_df, miss_df, unflanked_seq, seq_status) -> dict:
    # determine consensus sequence
    seq_start, seq_end = re.search(unflanked_seq, "".join(base_counts.index.tolist())).span()
    base_counts = base_counts.iloc[seq_start:seq_end].copy()
    consensus_seq = "".join([base_counts.columns[bp_idx] for bp_idx in base_counts.to_numpy().argmax(axis=1)])
    consensus_match = consensus_seq == unflanked_seq

    n_mismatches = mut_df.to_numpy().flatten().tolist().count(True)
    n_missense = miss_df.to_numpy().flatten().tolist().count(True)

    total_seqs = seq_status.shape[0]
    n_correct = seq_status[seq_status.correct].shape[0]
    n_syn = seq_status[seq_status.synonymous & ~seq_status.missense].shape[0]
    n_miss = seq_status[seq_status.missense].shape[0]

    d = {
        'reference_seq':unflanked_seq,
        'consensus_seq':consensus_seq,
        'consensus_match':consensus_match,
        'n_mutations':n_mismatches,
        'n_missense_mutations':n_missense,
        'total_seqs':total_seqs,
        'n_correct':n_correct,
        'n_synonymous':n_syn,
        'n_missense':n_miss
    }

    return d

def tar_output(output_dir, dest_dir) -> None:
    run(f'tar -czf {join(dest_dir, "output.tar.gz")} {output_dir}', shell=True, check=True)


def teardown(output_dir) -> None:
    """Remove temporary files created during analysis."""

    files = [f for f in listdir(output_dir) if f.endswith('tmp')]
    for f in files:
        remove(join(output_dir, f))


def main(
    seq_id: str,
    experiment: str,
    flanked_ref_fasta = 'ref_fastas/gfp_library_flanked.fasta',
    unflanked_ref_fasta = 'ref_fastas/gfp_library.fasta',
    mutations_dir: str = 'read_files/mutations',
    filtered_reads_dir = 'read_files/filtered_reads',
    alignment_dir: str = 'read_files/alignments'

):


    output_dir = join(mutations_dir, experiment, seq_id)
    if not isdir(output_dir):
        print('Making output directory...')
        makedirs(output_dir)
    else:
        print('Output directory exists')

    # define important function values
    flanked_sequence = retrieve_library_seq(seq_id, flanked_ref_fasta)
    unflanked_sequence = retrieve_library_seq(seq_id, unflanked_ref_fasta)
    mut_threshold = 1

    # define file paths relative to output_dir
    freads_tmp_file = join(output_dir, 'freads.txt.tmp')
    aligned_tmp_file = join(output_dir, 'aligned.bam.tmp')
    seq_status_tmp_file = join(output_dir, 'seq_status.csv')
    base_counts_file = join(output_dir, 'basecounts.csv')
    mut_df_file = join(output_dir, 'mutations.csv')
    miss_df_file = join(output_dir, 'missense_mutations.csv')
    stats_file = join(output_dir, 'stats.yml')
    total_reads_file = join(output_dir, 'total_reads.txt')

    # get filtered pacbio reads for `seq_id` and write to file - this data is used to quickly search
    # bam alignments to generate base_counts
    print('Gathering filtered PacBio reads...')
    freads = pd.concat(
        [pd.read_csv(join(filtered_reads_dir, f), usecols=['read_id', 'query']) for f in FILTERED_PACBIO_READS[experiment]],
        ignore_index=True
    )

    with open(freads_tmp_file, 'w', encoding='UTF-8') as f:
        for _, row in freads[freads['query'] == seq_id].iterrows():
            f.write(f'{row.read_id}\n')

    with open(total_reads_file, 'w', encoding='UTF-8') as f:
        f.write(f'There are {len(freads[freads["query"] == seq_id])} filtered_reads.')

    if len(freads[freads['query'] == seq_id]) > 0:
        # extract correct reads from pacbio presort files and write to temporary alignment file
        # for fast(er) iteration
        print('Extracting PacBio reads...')
        pacbio_files = [join(alignment_dir, f) for f in PACBIO_ALIGNMENTS[experiment]]
        samtools_cmd = f"samtools cat {' '.join(pacbio_files)} | samtools view --bam --with-header --qname-file {freads_tmp_file} --output {aligned_tmp_file}"
        run(samtools_cmd, shell=True, capture_output=False, encoding='UTF-8', check=False)

        # Generate base_counts dataframe
        base_counts = retrieve_basecounts(
            aligned_tmp_file,
            flanked_sequence
        )
        base_counts.to_csv(base_counts_file)

        mut_df = retrieve_mut_df(base_counts, mut_threshold)
        mut_df.to_csv(mut_df_file)

        miss_df = retrieve_missense_df(
            mut_df, unflanked_sequence,
            flank_offset(flanked_sequence, unflanked_sequence)
        )
        miss_df.to_csv(miss_df_file)


        # determine which sequences are designed, synonymous, or missense
        print('Assessing sequence status...')
        sequence_status = []
        for read in tqdm(AlignmentFile(aligned_tmp_file)):
            s_status = assess_sequence(read, flanked_sequence, mut_df, miss_df)
            sequence_status.append(
                {'read_id': read.query_name} | s_status
            )

        sequence_status = pd.DataFrame.from_dict(sequence_status)
        sequence_status.to_csv(seq_status_tmp_file)
        
        # if there are mutations, then plot them
        if np.any(mut_df.to_numpy().flatten() == True):
            # working on making that graph
            plot_mutation_qscores(
                AlignmentFile(aligned_tmp_file),
                flanked_sequence,
                flank_offset(flanked_sequence, unflanked_sequence),
                output_dir
            )

        seq_stats = sequence_statistics(
            base_counts,
            mut_df,
            miss_df,
            unflanked_sequence,
            sequence_status
        )

        with open(stats_file, 'w', encoding='UTF-8') as f:
            yaml.dump(
                {'seq_id':seq_id, 'experiment':experiment} | seq_stats,
                f,
                default_flow_style=False,
                sort_keys=False
            )
    else:
        print('There are no reads. Program exiting.')

    # remove temporary files
    teardown(output_dir)

if __name__ == "__main__":
    CLI(main, as_positional=False)
