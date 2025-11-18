# relaive to read_files directory, which this changes into
USEARCH=../usearch
# location of downloaded ngs files
RAW_DATA=../../data/raw_sequencing_files
# storage location for data files in working directory
DATA_DIR=data
OUTPUT_DIR='output'

mkdir $OUTPUT_DIR
cd $DATA_DIR


# unzip files
echo Unzipping files
gunzip pcrs_R1.fastq.gz
gunzip pcrs_R2.fastq.gz

echo Splitting large data files into files with 11M reads...
split pcrs_R1.fastq -l 44000000 pcrs_R1_ --numeric-suffixes --additional-suffix=.fq
split pcrs_R2.fastq -l 44000000 pcrs_R2_ --numeric-suffixes --additional-suffix=.fq

# remove now redundant large files
/bin/rm pcrs_R1.fastq pcrs_R2.fastq

for SUBSAMPLE in *R1*fq; do
    BASENAME=${SUBSAMPLE%.*}
    FILE_NO=$(echo $BASENAME | grep -Eo [0-9]{2})
    echo ===== PROCESSING FILE $FILE_NO ======

    # merge reads - use autodetection of reverse file name
    ../$USEARCH -fastq_mergepairs $SUBSAMPLE -fastqout merged_$FILE_NO.fq

    #filter for quality
    ../$USEARCH -fastq_filter merged_$FILE_NO.fq -fastq_maxee 1.0 -fastq_minlen 110 -fastaout filtered_$FILE_NO.fa
    /bin/rm merged_$FILE_NO.fq

    ../$USEARCH -fastx_uniques filtered_$FILE_NO.fa -sizeout -relabel uniq -fastaout uniques_$FILE_NO.fa
    /bin/rm filtered_$FILE_NO.fa
done


cd ..
# filter concatenate unique files
python 01_concatenate_unique_sequences.py
cd $DATA_DIR

# search uniques_all.fa for designed oligo sequences - this is output from `concatenate_unique_sequences.py`
../$USEARCH -search_oligodb uniques_all.fa -db ../../../data/fastas/2024-05-22_scan-lib_twist_order.fa -strand both -maxdiffs 3 -userout uniques_all_barcode_hits.txt -notmatched unmatched.fa -userfields query+target+qlor+qhir+alnlen+ql+mism+diffs+qstrand

# search uniques_all.fa only for barcode with flanking GG site and BsaI binding site
# these outputs are written directly to data dir
../$USEARCH -search_oligodb uniques_all.fa -db ../../../data/fastas/2024-05-22_scan-lib_twist_order_GGInsert_poolA.fa -strand both -maxdiffs 3 -notmatched ../$OUTPUT_DIR/notmatched_GGInsert.fa -userout ../$OUTPUT_DIR/uniques_all_GGInsert_hits.txt -userfields query+target+qlor+qhir+alnlen+ql+mism+diffs+qstrand+qseq+trowdots

# keep copy of barcode hits
cp uniques_all_barcode_hits.txt ../$OUTPUT_DIR/uniques_all_barcode_hits.txt
cp unmatched.fa ../$OUTPUT_DIR/unmatched.fa

cd ..

# then process those hits by running
python 02_get_pcr_counts.py
python 03_get_gginserts_counts.py

# remove unique files
/bin/rm $DATA_DIR/uniques*fa
