USEARCH=../usearch

# ~~~~ DOWNLOAD NGS FILES TO DATA_DIR ~~~~
DATA_DIR=data

mkdir output
mkdir $DATA_DIR

cd $DATA_DIR

# unzip files
echo Unzipping files
gunzip jscan_R1.fastq.gz
gunzip jscan_R2.fastq.gz

echo Splitting large data files into files with 11M reads...
split jscan_R1.fastq -l 44000000 jscan_R1_ --numeric-suffixes --additional-suffix=.fq
split jscan_R2.fastq -l 44000000 jscan_R2_ --numeric-suffixes --additional-suffix=.fq

# remove now redundant large files
/bin/rm jscan_R1.fastq jscan_R2.fastq

for SUBSAMPLE in *R1*fq; do
    BASENAME=${SUBSAMPLE%.*}
    FILE_NO=$(echo $BASENAME | grep -Eo [0-9]{2})
    echo ===== PROCESSING FILE $FILE_NO ======

    # merge reads - use autodetection of reverse file name
    ../$USEARCH -fastq_mergepairs $SUBSAMPLE -fastqout merged_$FILE_NO.fq

    # orient reads to be forward direction
    ../$USEARCH -orient merged_$FILE_NO.fq -db ../../../data/fastas/fwd_orient_primers.fasta -fastqout merged_fwd_$FILE_NO.fq
    /bin/rm merged_$FILE_NO.fq

    # Truncate fasta name - keep barcodes for now...
    ../$USEARCH -fastx_truncate merged_fwd_$FILE_NO.fq -stripleft 30 -stripright 20 -fastqout stripped_$FILE_NO.fq
    /bin/rm merged_fwd_$FILE_NO.fq

    #filter for quality
    ../$USEARCH -fastq_filter stripped_$FILE_NO.fq -fastq_maxee 1.0 -fastq_minlen 25 -fastaout filtered_$FILE_NO.fa
    /bin/rm stripped_$FILE_NO.fq

    ../$USEARCH -fastx_uniques filtered_$FILE_NO.fa -sizeout -relabel uniq -fastaout uniques_$FILE_NO.fa
    /bin/rm filtered_$FILE_NO.fa
done

cd ..
# filter concatenate unique files
python 01_concatenate_unique_sequences.py
cd $DATA_DIR


# then run usearch -search_oligodb against output from `concatenate_unique_sequences.py`
../$USEARCH -search_oligodb uniques_all.fa -db ../../../data/fastas/2024-08-29_barcodes.fa -strand plus -maxdiffs 3 -userout uniques_all_barcode_hits.txt -userfields query+target+qlo+qhi+alnlen+ql+mism+diffs

# keep copy of barcode hits
cp uniques_all_barcode_hits.txt ../output/uniques_all_barcode_hits.txt

cd ..

# then process those hits by running
python 02_filter_hits.py

# remove unique files
#/bin/rm read_files/uniques*fa
