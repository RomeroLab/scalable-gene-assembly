from os import listdir, makedirs
from os.path import join, exists
from subprocess import run
from tqdm import tqdm

NGS_DIR = 'demux'
REF_DIR = 'ref_seqs'
ALN_DIR = 'alignments'

# reference fasta
REF_FASTA = 'reference_fasta.fa'

TO_ALN = [
    # LIBRARY 1
    'lib1_a.bam',
    'lib1_b.bam',
    'lib1_c.bam',
    'lib1_d.bam',
    'lib1_e.bam',

    # LIBRARY 2
    'lib2_b.bam',
    'lib2_c.bam',
]

def main():

    # make output directory if it does not already exist
    if not exists(ALN_DIR):
        makedirs(ALN_DIR)

    for file in TO_ALN:
        file_handle = file.partition('.')[0]

        cmd = (
            f'pbmm2 align {join(REF_DIR, REF_FASTA)} {join(NGS_DIR, file)} ' +
            f'{join(ALN_DIR, file_handle+".aln.bam")} --preset HiFi ' +
            f'--log-level FATAL --num-threads 8'
        )

        run(
            cmd,
            shell=True,
            capture_output=False,
            encoding='UTF-8',
            check=False
        )

if __name__ == "__main__":
    main()
