# Processing pipeline for Rubisco and Cas9 libraries

Here we provide the code with instructions on how to reproduce the data processing pipeline for the Rubisco and Cas9 libraries. All files can be run using the ngs_processing Conda environment. Please see each section for details.

## Preprocessing: Split raw NGS files to small chunks

This step a) splits the large bamfiles into smaller chunks and b) converts them into fastas. Before running this, download the correct raw NGS files and place into the `raw_ngs_files` directory.

```
sh 00_split_files.sh
```

#### Raw files
`lib1-hifi_reads.bam`
`lib2-hifi_reads.bam`

## 1. Sort reads into libraries

Reads are sorted based on the barcodes on the upstream and downstream ends. Barcodes may be missing up to the first five bases on the upstream barcode or last five bases on the downstream barcode since sequencing quality can be poor for the very first and last bases for reads.

This step may be run on a high-throughput system. If you do that, make sure to put all of the output files into a temorary directory called `tmp_01a`.

```
# for each fasta file [FILE], run:
python 01a_get_demux_reads.py --seq_file [FILE] --output_dir tmp_01a

# concatenate individual output files from previous step
python 01b_concatenate_data.py output_01a read_ids

# remove tmp directory
rm -r tmp_01a
```

## 2. Split large bamfiles into smaller bamfiles based on barcode identity from Step 1

Files are defined in script. Uses the read id splits found in `read_ids` directory to produce smaller bamfiles sorted by library. It also produces a bamfile for each NGS file containing unassigned reads.

```
python 02_demux_files.py
```

## 3. Align library sequences to demux files

Files are defined in script. Aligns library reference sequences using `pbmm2` to produce an alignment file for each library file.

```
python 03_make_alignments.py
```

## 4. Parse alignments

Characterize the quality of the aligned sequences to assess those that are correct and extract counts for sequence perfect reads, edit distances, and total reads. `ref_seqs/reference_fasta.fa` is a file that contains all rubisco and cas9 sequences.

The first script produces outline

```
python 04a_process_alignments.py ref_seqs/reference_fasta.fa
python 04b_process_alignments.py
```

# Final output
---

After running these scripts, the final sequence perfect counts, total read stats, and edit distance stats are output to a directory called `counts`. These data are the same as found in `/data/sequencing_counts/rubisco_cas9`.



