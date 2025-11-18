from os import listdir, makedirs
from os.path import join, exists
from subprocess import run
from tqdm import tqdm

READS_DIR = 'read_ids'
NGS_DIR = 'raw_ngs_files'
DEMUX_DIR = 'demux'

DEMUX_FILES = {
    'lib1-hifi_reads.bam':[
        'lib1_a_reads.txt',
        'lib1_b_reads.txt',
        'lib1_c_reads.txt',
        'lib1_d_reads.txt',
        'lib1_e_reads.txt',
        ],
    'lib2-hifi_reads.bam':[
        'lib2_b_reads.txt',
        'lib2_c_reads.txt',
        ],
}

def get_demux_fname(file):

    return "_".join(file.split('_')[:2])

def main():

    # make output directory if it does not already exist
    if not exists(DEMUX_DIR):
        makedirs(DEMUX_DIR)

    print(f'DEMUTLIPLEXING {len(DEMUX_FILES)} NGS FILES')
    for ngs_file in tqdm(DEMUX_FILES, ncols=100,leave=True):
        for reads_file in tqdm(
                DEMUX_FILES[ngs_file],
                ncols=70,
                leave=False
                ):

            demux_file_name = get_demux_fname(reads_file)

            samtools_cmd = (
                'samtools view --bam --with-header ' +
                f'--qname-file {join(READS_DIR, reads_file)} ' + 
                f'--output {join(DEMUX_DIR, demux_file_name+".bam")} ' +
                f'{join(NGS_DIR, ngs_file)}'
                )
        
            # split read file
            run(
                samtools_cmd,
                shell=True,
                capture_output=False,
                encoding='UTF-8',
                check=False
            )

if __name__ == "__main__":
    main()
