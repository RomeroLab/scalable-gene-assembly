USEARCH=../usearch

# directory to process all files locally
DATA_DIR=data

# move into data dir
cd $DATA_DIR

echo Gunzipping file...
# unzip file so we can rename and process data
gunzip fscan_ont_data.fq.gz

# rename the data - makes names easier to handle and takes up less space
echo Renaming rec IDs in fastq file...
awk '{print (NR%4 == 1) ? "@"FILENAME"_" ++i : $0}' fscan_ont_data.fq > renamed.fq

# delete gunzipped original data file
/bin/rm fscan_ont_data.fq

# split into smaller files so you can process in parallel with multiple jobs
echo Splitting large file into manageable sizes...
split renamed.fq -l 400000 fscan_ --suffix-length 4 --numeric-suffixes --additional-suffix=.fq
/bin/rm renamed.fq

cd ..

echo Done!
