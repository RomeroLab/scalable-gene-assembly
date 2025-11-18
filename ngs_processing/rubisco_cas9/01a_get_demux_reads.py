import regex as re
import sys
import pandas as pd
from os.path import join, exists
import os

from Bio import SeqIO
from Bio.Seq import Seq
from tqdm import tqdm
from pysam import AlignmentFile
from subprocess import run
import csv
from jsonargparse import CLI

BARCODES: dict = {
    'afor': 'AGTAAAGCATAGTGCCCAGC',
    'arev': 'TCACATAGAAGGACATGGCG',
    'bfor': 'AGTACGGACACCAAGATTGC',
    'brev': 'TCACTTGGTATCGAGAACGG',
    'cfor': 'AGTAGTATCCGAATCGCTGC',
    'crev': 'TCAGCCTTTCATTGATTGCG',
    'dfor': 'AGTATCTCAGCAAGGGCAAC',
    'drev': 'TCAGGGATGACCGAAAAGTC',
    'efor': 'AGTATTAGGCGTCAAGGTCC',
    'erev': 'TCATCGACAAGATACAGGCG'
}

def get_upstream_pattern(bc: str, n_bases: int = 5):
    wobble_pattern = lambda x: f'{x}{{0,1}}'

    return "".join([wobble_pattern(n) for n in bc[:n_bases]]) + bc[n_bases:]

def get_downstream_pattern(bc: str, n_bases: int = 5):
    wobble_pattern = lambda x: f'{x}{{0,1}}'

    return  bc[:-n_bases] + "".join([wobble_pattern(n) for n in bc[-n_bases:]]) + '$'

def bc_content(read: str, barcodes: dict = BARCODES):
    
    start_matches = None
    end_matches = None
    all_matches = []

    # gather match information
    for bc_id, bc_seq in barcodes.items():
        bc_seq_rc = str(Seq(bc_seq).reverse_complement())

        pat_upstream_bc = get_upstream_pattern(bc_seq)
        pat_upstream_bc_rc = get_upstream_pattern(bc_seq_rc)


        pat_downstream_bc = get_downstream_pattern(bc_seq)
        pat_downstream_bc_rc = get_downstream_pattern(bc_seq_rc)

        # flanking bcs are allowed partial matches due to proximity to end of read
        # get upstream_bc by using match
        if re.match(
            f'{pat_upstream_bc}|{pat_upstream_bc_rc}',
            read,
            flags=re.IGNORECASE,
        ) is not None:
            start_matches = bc_id
        
        # get downstream_bc by using search and then specifying end of string using $
        if re.search(
            f'{pat_downstream_bc}|{pat_downstream_bc_rc}',
            read,
            flags=re.IGNORECASE,
        ) is not None:
            end_matches = bc_id
        
        # Don't allow insertions/deletions in middle of read
        all_matches.extend(
            [bc_id] * len(re.findall(
                f'(?:{bc_seq}){{s<=1}}|(?:{bc_seq_rc}){{s<=1}}',
                read,
                flags=re.IGNORECASE
            ))
        )

    end_bcs = {'upstream_bc':start_matches, 'downstream_bc':end_matches}
    all_bc_hits = {bc:all_matches.count(bc) for bc in (BARCODES.keys())}

    return end_bcs|all_bc_hits


def main(seq_file: str, output_dir: str = "tmp_01a"):

    recs = SeqIO.parse(seq_file, 'fasta')
    file_handle = seq_file.split('.')[0]
    csv_header = ['read_id','upstream_bc','downstream_bc'] + list(BARCODES.keys()) + ['cassette','read_len']
    output_file = join(output_dir, f'{file_handle}_demux_data.csv')

    # if output dir doesn't exist, make it
    if not exists(output_dir):
        os.makedirs(output_dir)
    
    # write csv file header
    with open(output_file, 'w', newline='', encoding='UTF-8') as f:
        writer = csv.DictWriter(f, fieldnames=csv_header)
        writer.writeheader()
    print(csv_header)
    for rec in tqdm(recs, disable=False):
        d = {'read_id':rec.id}|bc_content(str(rec.seq))|{'cassette':None,'read_len':len(str(rec.seq))}

        if None not in [d['upstream_bc'], d['downstream_bc']]:
            if d['upstream_bc'][0] == d['downstream_bc'][0]:
                d['cassette'] = d['upstream_bc'][0]
        print(d)
        # write row to csv
        with open(output_file, 'a', newline='', encoding='UTF-8') as f:
            writer = csv.DictWriter(f, fieldnames=csv_header)
            writer.writerow(d)


if __name__ == "__main__":
    CLI(main, as_positional=False)
