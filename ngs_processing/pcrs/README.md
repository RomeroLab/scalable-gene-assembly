# Analyze amplified oligos for jscan and fscan experiments

We ran Illumina sequencing on the amplified oligos used in the jscan and fscan assemblies. This is the code to reproduce analysis pipeline.

The compressed files are ~3GB each. Uncompressed they are ~18GB each. Make sure you have at least 40GB of space available.

This pipeline uses usearch. Make sure it is compatible with your system.

## 1. Download data

Download the raw NGS files into the `data` directory.

#### Raw files
`pcrs_R1.fastq.gz`
`pcrs_R2.fastq.gz`

## 2. Run analysis

Run the following command:

`sh process_oligo_pcr.sh`

