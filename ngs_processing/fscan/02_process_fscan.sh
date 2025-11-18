#!/bin/bash

FILE=$1
BASENAME=${FILE%.*}
FILE_NO=$(echo $BASENAME | grep -Eo [0-9]{4})
USEARCH=./../usearch
OUT_DIR=output

echo $FILE $BASENAME $FILE_NO

#input files
# change these file paths if relative path for data is not ./fastq_files
SEQ_DB="../../data/fastas/fwd_orient_primers_bcs.fa"
BARCODE_CSV=../../data/2024-08-29_barcodes.csv

# output files
# mkdir output

OLIGO_OUTPUT=$OUT_DIR/hits_$FILE_NO.txt
EVALREADS_FILE=$OUT_DIR/evalreads_$FILE_NO.csv
STATS_FILE=$OUT_DIR/stats_$FILE_NO.yml
UNMATCHED_FILE=$OUT_DIR/unmatched_$FILE_NO.fa

# search oligos against readfile
echo Matching oligos against reads...
$USEARCH -search_oligodb $FILE \
	-db $SEQ_DB \
	-userout $OLIGO_OUTPUT \
	-maxdiffs 3 \
	-strand both \
	-notmatched $UNMATCHED_FILE \
	-userfields query+target+ql+qlor+qhir+mism+qstrand+alnlen \
	-threads 6

#sleep 10m

echo Scoring matched reads...
python 02_score_fscan_data.py \
    --hit_file $OLIGO_OUTPUT \
    --barcode_file $BARCODE_CSV \
    --read_output $EVALREADS_FILE \
    --stats_output $STATS_FILE

#mv $EVALREADS_FILE $STATS_FILE unmatched_$FILE_NO.fa $OLIGO_OUTPUT output
