import os
from os.path import join, exists

from tqdm import tqdm

import pandas as pd


# input parsed alignments
INPUT_DIR = 'parsed_alignments'
OUTPUT_DIR = 'counts'
# library sequences
RUBISCO_SEQS = '../data/2025-06-03_rubisco_optimization_results.csv'
CAS9_SEQS = '../data/2025-06-03_cas9_optimization_results.csv'

# other parameters
QSCORE_THRESH = 30

# libraries to parse
LIBRARIES = [
    'lib1_a.csv',  # full rubisco library
    'lib1_b.csv',  # second omega solution
    'lib1_c.csv',  # synthesis replicate
    'lib2_c.csv',  # pcr replicate
    'lib2_b.csv',  # assembly replicate
    'lib1_d.csv',  # Cas9 d1 band
    'lib1_e.csv',  # Cas9 e1 band
]

LDIST_LIBS = {
    'lib1_a.csv': RUBISCO_SEQS,  # original, rubisco
    'lib1_d.csv': CAS9_SEQS,  # Cas9 d1 band
    'lib1_e.csv': CAS9_SEQS,  # Cas9 e1 band
}

TOTAL_READS_DF = 'total_read_cnts.csv'


# functions to calculate the edit distance between a library sequence and read sequence
def calculate_ldist(row):
    """Calculate number of mismatches, insertions, and deletions to
    make the read sequence and reference sequence equal.
    """

    return row.mismatch + row.insertion + row.deletion

def qaln_within_ref(row):
    """Check that length of sequence alignment is within 10 bp of
    the reference sequence
    """

    return abs(row.qaln_len - row.ref_len) <= 10


def main():
    """Consolidate statistics from parsed alignments."""

    # make output directory if it does not already exist
    if not exists(OUTPUT_DIR):
        os.makedirs(OUTPUT_DIR)

    # initialize dataframe storing total read counts
    pd.DataFrame(
        columns=['library','total_reads','qscore_reads']
    ).set_index('library').to_csv(join(OUTPUT_DIR, TOTAL_READS_DF))

    print('Processing parsed alignments...')
    for lib in tqdm(LIBRARIES, ncols=70):
        # name of library
        lib_name = lib.rpartition('.')[0]
        cnts_output = lib_name+'_seq_perfect_cnts.csv'

        df = pd.read_csv(join(INPUT_DIR, lib))
        total_aln = df.read_id.nunique()  # total unique reads

        # drop reads that don't pass qscore threshold
        df = df[df.min_qscore >= QSCORE_THRESH]
        n_qscore = df.read_id.nunique()   # n unique reads that pass qscore

        # recored number of reads
        pd.DataFrame.from_dict({
            'library':[lib_name],
            'total_reads':[total_aln],
            'qscore_reads':[n_qscore]
        }).set_index('library').to_csv(
            join(OUTPUT_DIR, TOTAL_READS_DF), mode='a',header=None
        )

        # save number of sequence-perfect reads
        df.set_index('sequence_perfect').loc[True].gene_id.value_counts().to_csv(
            join(OUTPUT_DIR, cnts_output)
        )

        # calculate ldist if cas9 or rubisco
        if lib in LDIST_LIBS:
            ldist_output = lib_name + '_ldist.csv'

            # calculate if aligned sequence is within 10 bp of reference
            df['within_ref'] = df.apply(qaln_within_ref, axis=1)
            # calculate edit distance
            df['ldist'] = df.apply(calculate_ldist, axis=1)

            df[
                (df.within_ref) &
                (df.substitution <= 48)
            ].drop_duplicates(subset='read_id').ldist.sort_values().value_counts().to_csv(
                join(OUTPUT_DIR, ldist_output)
            )

if __name__ == "__main__":
    main()
