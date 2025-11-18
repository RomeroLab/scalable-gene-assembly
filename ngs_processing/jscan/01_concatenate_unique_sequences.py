"""Combine unique sequences across unique fastas and update 'size'"""

from os import listdir
from os.path import join
import re
from tqdm import tqdm

from Bio import SeqIO


def get_size(rec_id) -> int:
    """Get size from rec_id description when preceeded by `size=`"""

    return int(re.findall('(?<=size\=)[0-9]+', rec_id)[0])

def concatenate_reads(files):

    seqs = {}

    for fa in tqdm(files, total=len(files), ncols=100, leave=True):
        recs = SeqIO.parse(fa, 'fasta')
        for rec in tqdm(recs, leave=False):
            #print(rec.id)
            sequence = str(rec.seq)
            if sequence.startswith('CTAA') and sequence.endswith('CATT'):
                try:
                    seqs[sequence] += get_size(rec.id)
                except KeyError:
                    #print(rec.id)
                    seqs[sequence] = get_size(rec.id)

    return seqs


def main(prefix: str = 'unique', outfile='data/uniques_all.fa'):
    files = [join('data', f) for f in listdir('data') if f.startswith('unique')]

    print(f'Found {len(files)} files matching file prefix "{prefix}":')
    for f in files:
        print(f)

    print(f"\nConcatenating unique reads across files. Output is written to {outfile}.")

    unique_seqs = concatenate_reads(files)

    print(f'\nFound {len(unique_seqs)} unique sequences across files')

    with open(outfile, 'w') as f:
        for i, (seq, cnt) in enumerate(unique_seqs.items()):
            f.write(f'>uniq{i};size={cnt};\n{seq}\n')

if __name__ == "__main__":
    main()
