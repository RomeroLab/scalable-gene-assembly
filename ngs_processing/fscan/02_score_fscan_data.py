"""Score fscan data."""

from os.path import splitext
import pandas as pd
import numpy as np
import yaml
from Bio import SeqIO

from tqdm import tqdm
from jsonargparse import CLI


def frag_lengths(read_df):
    read_df = read_df.sort_values('qlor')
    
    # start_offset = read_df.aln_start.tolist()[0]
    arr = np.arange(0, read_df.read_len.iloc[0])
    frag_lens = list(map(len, np.split(arr, read_df.qlor.to_numpy())))[1:-1]  # [1:-1] removes tails before and after flank sequence

    return frag_lens

def is_contiguous_assignments(read_df):
    frag_lens = frag_lengths(read_df)

    first_frag = 24 <= np.array(frag_lens[0]) <= 35  # I think this should be 33, but I'm giving an allowance.

    if len(frag_lens) > 1:
        middle_frags = np.all(np.vectorize(lambda x: 27 <= x <= 31)(np.array(frag_lens[1:])))
        return middle_frags and first_frag

    elif len(frag_lens) == 1:
        return first_frag

    else:
        raise ValueError('Read is empty. Evaluate why it slipped past `is_empty_read`.')

def is_empty_read(read_df):
    read_df = read_df.sort_values('qlor', ascending=True).iloc[1:-1]
    return len(read_df) == 0

def is_flanked_read(read_df) -> bool:
    """Determine if read is flanked based on the condition that subra_84 and subra 88
    must be present just once and they are present on the end."""

    flanks_present_once: bool = False
    flanks_first_last: bool = False

    if issubclass(pd.DataFrame, type(read_df)):
        bcs = read_df.sort_values(by='qlor').bc_id.tolist()
        first_last_bcs = [bcs[0], bcs[-1]]

        flanks_present_once = (bcs.count('subra_84') == 1) & (bcs.count('subra_88') == 1)
        flanks_first_last = ('subra_84' in first_last_bcs) and ('subra_88' in first_last_bcs)

    return (flanks_present_once and flanks_first_last)


def same_sense_flanks(read_df) -> bool:
    subra_sense = read_df.set_index('bc_id').loc[['subra_88','subra_84']].qstrand.unique()

    return subra_sense.size == 1


def evaluate_read(read_df, bc_df) -> dict:
    """Pass through only flanked reads"""

    # define variables
    assembly_code: str = None
    single_gene: bool = None
    gene_id: int = None
    single_pool: bool = None
    trial_id: int = None
    obs_nfrags: int = None
    expected_nfrags: int = None
    correct_assembly: bool = False
    contiguous_assignments = False

    # determine direction of read based on sense of subra primer alignments    
    subra_sense = read_df.set_index('bc_id').loc[['subra_88','subra_84']].qstrand.unique()
    #if subra_sense.size != 1:
    #    print(read_df)
    #    raise ValueError('Barcode matches were made with multiple direction qstrand with subra primers.')

    # there are some cases where a barcode may be aligned in the opposite sense.
    # So take flank senses and keep alignments only in that direction
    read_df = read_df[read_df.qstrand == subra_sense.item()]

    # retrieve assembly code - always align in ascending order because qlor is independent
    # of alignment direction
    read_df = read_df.sort_values('qlor', ascending=True).reset_index()
    obs_bcs = read_df[~read_df.bc_id.str.contains('subra')].bc_id.astype(int).tolist()
    assembly_code = "|".join(map(str, obs_bcs))

    # determine if fragments from single gene - if so, get that gene
    single_gene = bc_df.loc[obs_bcs].gene_id.unique().size == 1
    if single_gene:
        gene_id = bc_df.loc[obs_bcs].gene_id.unique()[0]

    # determine if fragments from single pool - if so, get that pool
    single_pool = bc_df.loc[obs_bcs].trial_id.unique().size == 1
    if single_pool:
        trial_id = bc_df.loc[obs_bcs].trial_id.unique()[0]

    # get number of observed fragments
    obs_nfrags = len(obs_bcs)

    # determine if has contiguous assignments
    contiguous_assignments = is_contiguous_assignments(read_df)

    # is assembly correct
    if single_gene:
        # filter out duplicated gene ID from jscan experiment
        correct_assembly = bc_df[bc_df.gene_id == gene_id].sort_index(ascending=True).index.tolist() == obs_bcs
        expected_nfrags = bc_df[bc_df.gene_id == gene_id].nfrags.unique()[0]

    # get length of aligned region starting and ending with first and last position of subra flanks
    aln_start = read_df.set_index('bc_id').loc['subra_84'].qlor
    aln_end = read_df.set_index('bc_id').loc['subra_88'].qhir
    aln_region = aln_end - aln_start

    alignment_coverage = read_df.aln_len.sum()

    return {
        'assembly_code':assembly_code,
        'contiguous':contiguous_assignments,
        'correct_assembly':correct_assembly,
        'gene_id':gene_id,
        'obs_nfrags':obs_nfrags,
        'expected_nfrags':expected_nfrags,
        'single_gene':single_gene,
        'single_pool':single_pool,
        'trial_id':trial_id,
        'assembly_len':aln_region,
        'assembly_coverage':alignment_coverage
    }


def main(
    hit_file: str,
    barcode_file: str,
    read_output: str = 'evalreads.csv',
    stats_output: str = 'stats.yml',
    mm_thresh: int = 3
):

    file_no = splitext(hit_file)[0].split('_')[-1]
    
    # load hit_file - it doesn't automatically have column names
    # column names depend on settings used with `usearch -search_oligodb` command
    data_fields = [
        'fasta_id',
        'bc_id',
        'read_len',
        'qlor',  # where alignment starts in query - the same regardless of qstrand
        'qhir',
        'mismatches',
        'qstrand',  # says if reads matched in forward (+) or reverse (-) direction
        'aln_len'
    ]

    df = pd.read_csv(hit_file, delimiter='\t', names=data_fields)
    df.set_index('fasta_id', inplace=True)
    df = df[df.mismatches <= mm_thresh].copy()

    # load barcode file and make sure gene names are unique between jscan and fscan experiments
    bc_df = pd.read_csv(barcode_file, index_col=0)
    bc_df.set_index('bc_id', inplace=True)

    # make gene_id unique between fscan and jscan exp
    bc_df.gene_id = bc_df.gene_id.astype(str)
    for index, row in bc_df.iterrows():
        exp = 'j' if row.nfrags == 2 else 'f'
        bc_df.loc[index, 'gene_id'] = f'{exp}{row.gene_id}'

    total_reads = 0
    unflanked_reads = 0
    empty_reads = 0
    mixed_sense_flanks = 0

    scored = []
    for read in tqdm(df.index.unique(), ncols=100):
        total_reads += 1
        tdf = df.loc[read]
        if is_flanked_read(tdf):
            if is_empty_read(tdf):
                empty_reads += 1
            else:
                if same_sense_flanks(tdf):
                    scored.append({'read_id':read} | evaluate_read(tdf, bc_df))
                else:
                    mixed_sense_flanks += 1
        else:
            unflanked_reads += 1

    scored = pd.DataFrame.from_dict(scored)

    nscored = scored.shape[0]  # if they were scored, then they were flanked reads that weren't empty.
    ncontigs = scored[scored.contiguous].shape[0]
    ncorrect = scored[scored.contiguous & scored.correct_assembly].shape[0]
    nsingle_gene = scored[scored.contiguous & scored.single_gene].shape[0]
    nsingle_trial = scored[scored.contiguous & scored.single_pool].shape[0]

    # count unmatched reads
    unmatched_reads = len(list([r.id for r in SeqIO.parse(f'output/unmatched_{file_no}.fa', 'fasta')]))

    stats: dict = {
        'matched_reads':total_reads,
        'unmatched_reads':unmatched_reads,
        'unflanked_reads':unflanked_reads,
        'empty_reads':empty_reads,
        'mixed_sense_flanks':mixed_sense_flanks,
        'scored_reads':nscored,
        'contiguous_reads':ncontigs,
        'correct_assemblies':ncorrect,
        'single_gene_reads':nsingle_gene,
        'single_trial_reads':nsingle_trial
    }

    # save scored reads and stats file
    scored.to_csv(read_output)
    with open(stats_output, 'w', encoding='UTF-8') as f:
        yaml.safe_dump(stats, f, width=100, allow_unicode=True, default_flow_style=False)


if __name__ == "__main__":
    CLI(main, as_positional=False)
