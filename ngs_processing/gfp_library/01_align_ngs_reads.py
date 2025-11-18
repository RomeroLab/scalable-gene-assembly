"""Align reference fasta to NGS file"""

from os.path import basename, join, exists
from os import makedirs, listdir
import subprocess
from tqdm import tqdm

from jsonargparse import CLI

# disable select pylint warnings
# pylint: disable=line-too-long

NGS_FILES = [
    'uniprot_rep1_presort.bam',
    'uniprot_rep2_presort.bam',

    'syngfp_rep1_presort.bam',
    'syngfp_rep2_presort.bam',

    'syngfp_assembly2_rep1_presort.bam',
    'syngfp_assembly2_rep2_presort.bam',

    'syngfp_rep1_GFP1.fq.gz',
    'syngfp_rep1_GFP2.fq.gz',
    'syngfp_rep1_GFP3.fq.gz',
    'syngfp_rep1_GFP4.fq.gz',
    'syngfp_rep1_GFP5.fq.gz',
    'syngfp_rep1_N1.fq.gz',
    'syngfp_rep1_N2.fq.gz',
    'syngfp_rep1_NEG.fq.gz',
    'syngfp_rep1_PreSort.fq.gz',
    'syngfp_rep2_GFP1.fq.gz',
    'syngfp_rep2_GFP2.fq.gz',
    'syngfp_rep2_GFP3.fq.gz',
    'syngfp_rep2_GFP4.fq.gz',
    'syngfp_rep2_GFP5.fq.gz',
    'syngfp_rep2_N1.fq.gz',
    'syngfp_rep2_N2.fq.gz',
    'syngfp_rep2_NEG.fq.gz',
    'syngfp_rep2_PreSort.fq.gz',
]

def main(
        input_dir: str,
        reference_fasta: str,
        output_dir: str
):

    """Align reference library to NGS read files using pbmm2.
    
    Args:
        read_files: List of files to align against reference fasta.
        reference_fasta: Reference fasta to align.
        output_dir: Where to write alignments.
    """

    if not exists(output_dir):
        makedirs(output_dir, exist_ok=False)

    read_files = [join(input_dir, f) for f in listdir(input_dir) if f in NGS_FILES]

    for read_file in tqdm(read_files, ncols=100, total=len(read_files), desc='Aligning'):
        # define alignment_file based on basename for read_file
        read_file_basename = basename(read_file).partition('.')[0]
        alignment_file = join(output_dir, read_file_basename+'.aln.bam')

        # define alignment command
        align_command = f"pbmm2 align {reference_fasta} {read_file} {alignment_file} --preset HiFi --log-level FATAL --num-threads 8"
        subprocess.run(align_command, shell=True, check=False)


if __name__ == "__main__":
    CLI(main, as_positional=False)
