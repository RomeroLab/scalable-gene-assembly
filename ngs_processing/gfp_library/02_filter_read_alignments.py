"""Extract subreads from long-read sequencing."""

# import re
from os.path import basename, join, exists
from os import makedirs, listdir
import regex
import csv

from tqdm import tqdm
from jsonargparse import CLI

import numpy as np
import pandas as pd

import pysam
from Bio import SeqIO


FILTERING_PROTOCOLS = {
    'uniprot_rep1_presort': "pacbio_facs1",
    'uniprot_rep2_presort': "pacbio_facs1",
    'syngfp_rep1_presort': "pacbio_facs4",
    'syngfp_rep2_presort': "pacbio_facs4",
    'syngfp_assembly2_rep1_presort': "pacbio_facs5",
    'syngfp_assembly2_rep2_presort': "pacbio_facs5",
    'syngfp_rep1_GFP1': "onp_facs4",
    'syngfp_rep1_GFP2': "onp_facs4",
    'syngfp_rep1_GFP3': "onp_facs4",
    'syngfp_rep1_GFP4': "onp_facs4",
    'syngfp_rep1_GFP5': "onp_facs4",
    'syngfp_rep1_N1': "onp_facs4",
    'syngfp_rep1_N2': "onp_facs4",
    'syngfp_rep1_NEG': "onp_facs4",
    'syngfp_rep1_PreSort': "onp_facs4",
    'syngfp_rep2_GFP1': "onp_facs4",
    'syngfp_rep2_GFP2': "onp_facs4",
    'syngfp_rep2_GFP3': "onp_facs4",
    'syngfp_rep2_GFP4': "onp_facs4",
    'syngfp_rep2_GFP5': "onp_facs4",
    'syngfp_rep2_N1': "onp_facs4",
    'syngfp_rep2_N2': "onp_facs4",
    'syngfp_rep2_NEG': "onp_facs4",
    'syngfp_rep2_PreSort': "onp_facs4"
}

def format_cigarstring(cstring: str) -> dict:
    """Extract cigarstring information from aligned read."""

    trailing_ends = regex.findall('[0-9]{1,}(?=S)', cstring)
    matches = sum(map(int, regex.findall('[0-9]{1,}(?=\=)', cstring)))
    mismatches = sum(map(int, regex.findall('[0-9]{1,}(?=X)', cstring)))
    insertions = sum(map(int, regex.findall('[0-9]{1,}(?=I)', cstring)))
    deletions = sum(map(int, regex.findall('[0-9]{1,}(?=D)', cstring)))

    return {
	'flanks':[int(e) for e in trailing_ends],
        'matches':matches,
        'mismatches':mismatches,
        'insertions':insertions,
        'deletions':deletions
    }

def correct_flank_lengths(cigarstring_flanks, upflank_range, downflank_range, d):

    # this is for WT GFP only
    if (len(cigarstring_flanks) == 1) and (d['query'] == 'wt_gfp'):
        up = cigarstring_flanks[0]
        return (upflank_range[0] <= up <= upflank_range[1])

    elif len(cigarstring_flanks) == 2:
        up = cigarstring_flanks[0]
        down = cigarstring_flanks[1]
        return ((upflank_range[0] <= up <= upflank_range[1])
                & (downflank_range[0] <= down <= downflank_range[1]))

    else:
        return len(cigarstring_flanks) == 2

def count_lt_qscore(a, min_qscore: int = 20, phred_offset: int = 33) -> int:
    """Count number of bases below 20 in quality
    
    Args:
        a: array of read qualities.
        min_qscore: minimum permissible qscore.
        phred_offset: value added to phred score to determine ASCII encoding.
    """
    return np.where(a - np.array(phred_offset) < min_qscore)[0].size

def filter_kayng_onp(
        read_attributes,
        plen = .98,
        map_quality = 60,
        # total_indels,
        mean_qscore = 30,
        mismatches = 5,
):
    insertions = 3
    deletions = 3
    read_len = 5200

    return ((float(read_attributes['plen']) >= float(plen))
        & (read_attributes['map_quality'] == map_quality)
        & (read_attributes['mismatches'] <= mismatches)
        & (read_attributes['insertions'] <= insertions)
        & (read_attributes['deletions'] <= deletions)
        & (read_attributes['mean_qscore'] >= mean_qscore)
        & (read_attributes['read_len'] <= read_len))

def filter_uniprot_onp(
        read_attributes,
        plen = .98,
        map_quality = 60,
        # total_indels,
        mean_qscore = 30,
        mismatches = 5,
):
    insertions = 3
    deletions = 3
    read_len = 4500
    return ((float(read_attributes['plen']) >= float(plen))
        & (read_attributes['map_quality'] == map_quality)
        & (read_attributes['mismatches'] <= mismatches)
        & (read_attributes['insertions'] <= insertions)
        & (read_attributes['deletions'] <= deletions)
        & (read_attributes['mean_qscore'] >= mean_qscore)
        & (read_attributes['read_len'] <= read_len))
    

def filter_kyang_pacbio(
        read_attributes,
        plen = .98,
        map_quality = 60,
        mean_qscore = 30,
        mismatches = 5
):
    insertions = 0
    deletions = 0
    upstream_flank_range = (4163 - 50, 4163 + 50)

    if read_attributes['query'] == 'wt_gfp':
        downstream_flank_range = (0, 2+6)
    else:
        downstream_flank_range = (2, 2+6)

    return ((float(read_attributes['plen']) >= float(plen))
        & (read_attributes['map_quality'] == map_quality)
        & (read_attributes['mismatches'] <= mismatches)
        & (read_attributes['insertions'] <= insertions)
        & (read_attributes['deletions'] <= deletions)
        & (read_attributes['mean_qscore'] >= mean_qscore)
        & correct_flank_lengths(read_attributes['flanks'], upstream_flank_range, downstream_flank_range, read_attributes))

def filter_uniprot_pacbio(
        read_attributes,
        plen = .98,
        map_quality = 60,
        mean_qscore = 30,
        mismatches = 5
):
    insertions = 0
    deletions = 0
    # determined from observed flank sizes
    upstream_flank_range = (3394 - 50, 3394 + 50)

    downstream_flank_range = (1, 1+7)

    return ((float(read_attributes['plen']) >= float(plen))
        & (read_attributes['map_quality'] == map_quality)
        & (read_attributes['mismatches'] <= mismatches)
        & (read_attributes['insertions'] <= insertions)
        & (read_attributes['deletions'] <= deletions)
        & (read_attributes['mean_qscore'] >= mean_qscore)
        & correct_flank_lengths(read_attributes['flanks'], upstream_flank_range, downstream_flank_range, read_attributes))

def main(
        input_dir: str,
        reference_fasta: str,
        output_dir: str = 'read_files/filtered_reads',

        # filter parameters
        plen: float = 0.98,
        map_quality: int = 60,
        min_qscore: int = 20,
        mismatches: int = 5,
        # insertions: int = 3,
        # deletions: int = 3,
        # indels: float = 5,
        mean_qscore: float = 30.,
):
    """Filter aligned reads from NGS reads aligned to reference fasta.
    
    Args:
        output_pfx: prefix to add to every file output in by this script
        fastq_file: NGS raw sequencing file
        upstream_flank: upstream sequence of DNA that defines beginning of insert region.
            Should be provided as .fasta.
        downstream_flank: downstream sequence of DNA that defines end of insert region
            Should be provided as a .fasta
        reference_fasta: library sequences in fasta format
        min_qscore: minimum quality score allowed in a read.
        subreads_dir: directory to write subreads files
        alignment_dir: directory to write alignment files
        processed_dir: directory to write processed files - the 'finished' form of output
        
    """
        # plen: precent identity of query to reference sequence
        # map_quality: lowest quality mapping score allowed - recommended value is 60.
        # mismatches: maximum number of mismatches allowed in an alignment
        # insertions: maximum number of insertions allowed in an alignment
        # deletions: maximum nuymber of deletions allowed in an alignment
        # indels: maximum number of indels allowed in an alignment
        # mean_qscore: minimum mean quality score allowed


    # ----- WRITE ALIGNED READS IN HUMAN-READABLE FORMAT FOR DOWNSTREAM PROCESSING -----

    if not exists(output_dir):
        makedirs(output_dir, exist_ok=False)

    alignment_files = [join(input_dir, f) for f in listdir(input_dir)]

    # define dictionary with reference sequence names and sequences to calculate plen
    ref_seq: dict = {r.name:str(r.seq) for r in SeqIO.parse(reference_fasta, 'fasta')}

    for alignment_file in tqdm(alignment_files, ncols=100, total=len(alignment_files), desc="File", leave=True):
        sample_name = basename(alignment_file).partition('.')[0]
        output_file = join(output_dir, sample_name+'.csv')


        # open samfile
        samfile = pysam.AlignmentFile(alignment_file)
        # output information on each read in useful format
        for read in tqdm(samfile, ncols=70, desc='Read', leave=False):

            d = {
                    'read_id': read.query_name,
                    'query': read.reference_name,
                    'qlen': len(ref_seq[read.reference_name]),
                    'alen': read.alen,
                    'plen': read.alen/len(ref_seq[read.reference_name]),
                    'map_quality': read.mapping_quality,
                    f'qscore_lt_{min_qscore}': count_lt_qscore(read.query_alignment_qualities, min_qscore=min_qscore, phred_offset=0),
                    'mean_qscore': sum(read.query_alignment_qualities)/len(read.query_alignment_qualities),
                    'query_alignment_sequence': read.query_alignment_sequence,
                    'cigarstring': read.cigarstring,
                    'read_len':len(read.seq)
            }

            d.update(format_cigarstring(read.cigarstring))

            read_pass = None
            if FILTERING_PROTOCOLS[sample_name] == 'pacbio_facs1':
                read_pass = filter_uniprot_pacbio(d, plen, map_quality, mean_qscore, mismatches)
            
            elif (FILTERING_PROTOCOLS[sample_name] == 'pacbio_facs4') or (FILTERING_PROTOCOLS[sample_name] == 'pacbio_facs5'):
                read_pass = filter_kyang_pacbio(d, plen, map_quality, mean_qscore, mismatches)

            elif FILTERING_PROTOCOLS[sample_name] == 'onp_facs4':
                read_pass = filter_kayng_onp(d, plen, map_quality, mean_qscore, mismatches)

            else:
                print('Sample does not match any sample filtering protocols.')
            # Decide whether or not to count this read
            if read_pass:
            # we write records iteratively to avoid memory problems. If outfile does not exist,
            # write it with the proper header.
                if not exists(output_file):
                    with open(output_file, 'w', newline='', encoding='UTF-8') as f:
                        fieldnames = list(d.keys())
                        writer = csv.DictWriter(f, fieldnames=fieldnames)

                        # write header
                        writer.writeheader()

                # write read to file
                with open(output_file, 'a', newline='', encoding='UTF-8') as f:
                    fieldnames = list(d.keys())
                    writer = csv.DictWriter(f, fieldnames=fieldnames)
                    writer.writerow(d)
            
        # remove duplicates
        fread_df = pd.read_csv(output_file, index_col=0)
        dup_reads = fread_df[fread_df.index.duplicated(keep=False)].index.unique()
        
        # save duplicated reads
        with open(join(output_dir, 'duplicated_reads.txt'), 'a') as f:
            for dup_read in dup_reads:
                f.write(f'{sample_name},{dup_read}')

        # rewrite filtered DF without duplicated reads if there are duplicated reads
        if len(dup_reads) > 0:
            fread_df[~fread_df.index.duplicated(keep=False)].to_csv(output_file)


if __name__ == "__main__":
    CLI(main, as_positional=False)
