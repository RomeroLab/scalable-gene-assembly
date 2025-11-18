# Jscan analysis

This pipeline reproduces our analysis of data in figure 2a. Follow below steps to run pipeline.

The datafiles are ~18GB when uncompressed. Please make sure you have enough disk space.

This pipeline uses usearch, which may not be compatible with all systems.


## 1. Download data

Download data into `data` directory.

#### Raw files
`jscan_R1.fastq.gz`
`jscan_R2.fastq.gz`

## 2. Run analysis pipeline

Run the following command:

`sh process_jscan.sh`

Output files are written to `output`. 

