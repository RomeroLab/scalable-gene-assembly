# GFP assembly analyses

This directory contains the analysis pipelines to assess assembly fidelity using PacBio sequencing and GFP brightness from FACS experiments.

These analyses take some time to do and can be run overnight.


## 1. Download data
Please download the raw data into the correct directories. 

#### raw_sequencing_files/facs1
```
uniprot_rep1_presort.bam
uniprot_rep2_presort.bam
```

#### raw_sequencing_files/facs4
```
# pacbio files
syngfp_rep1_presort.bam
syngfp_rep2_presort.bam

# oxford nanopore files
syngfp_rep1_GFP1.fq.gz
syngfp_rep1_GFP2.fq.gz
syngfp_rep1_GFP3.fq.gz
syngfp_rep1_GFP4.fq.gz
syngfp_rep1_GFP5.fq.gz
syngfp_rep1_N1.fq.gz
syngfp_rep1_N2.fq.gz
syngfp_rep1_NEG.fq.gz
syngfp_rep1_PreSort.fq.gz
syngfp_rep2_GFP1.fq.gz
syngfp_rep2_GFP2.fq.gz
syngfp_rep2_GFP3.fq.gz
syngfp_rep2_GFP4.fq.gz
syngfp_rep2_GFP5.fq.gz
syngfp_rep2_N1.fq.gz
syngfp_rep2_N2.fq.gz
syngfp_rep2_NEG.fq.gz
syngfp_rep2_PreSort.fq.gz
```

#### raw_sequencing_files/facs5

```
syngfp_assembly2_rep1_presort.bam
syngfp_assembly2_rep2_presort.bam
```

## 2. Run analysis

**IMPORTANT NOTE ON PBMM2 VERSION**
Two versions of pbmm2 were used to obtain the alignments used to identify correct assemblies and mutations. The different software versions generate slightly different results. To reproduce the exact data used in the paper, please use the specified version of pbmm2.

Version 1.7.0 was used to align the SynGFP data in facs4 experiment directories and version 1.14.99 was used in all other experiments.

To install version 1.7.0, please run the following. This will replace v1.14.99 included in `environment.yml` to v1.7.0.

```
conda create --clone ngs_processing --name pbmm2_170

conda activate pbmm2_170
conda install pbmm2=1.7.0
conda deactivate pbmm2
```

To analyze data, please run:

```
conda activate ngs_processing

# these four script sneed to complete before running the next set
sh run_facs1_seqs.sh
sh run_facs5_seqs.sh

# run with cloned environment
sh run_facs4_seqs.sh
sh run_facs4_negatives.sh

# consolidate data - run after above is complete
python 05_get_pacbio_counts.py
python 06_get_facs_counts.py
```

