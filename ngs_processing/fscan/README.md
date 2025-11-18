# Fscan ONT analysis pipeline

## 1. Download data

Download the raw data into the `data` directory. This file is 134GB zipped. This pipeline takes a long time to run and it's recommended to do it in parallel with mulitple jobs. The default script `process_fscan_data.sh` runs this sequentially. It will take a very long time. Please see below for sequential and parallel analysis options.

#### Raw files
`fscan_ont_data.fq.gz`

## 2a: Sequential processing

Run the following command:

`sh process_fscan_data.sh`


## 2b: Parallel processing - recommended

### i. First split fasta into multiple smaller fastas

`sh 01_preprocess_fscan_data.sh`

This produces thousands of fastas


### ii. Run analysis on individual fastas

For each fasta, run the following:

`sh 02_process_fscan.sh [FASTA]`


### iii. Consolidate all data

Place all data in `output` directory. The output from each job in step ii should have unique filenames.


### iv. Count all assemblies

`python 03_count_assemblies.py`

