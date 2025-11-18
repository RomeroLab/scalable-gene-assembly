FASTQ_DIR=data
OUTPUT_DIR=output

mkdir $OUTPUT_DIR

sh 01_preprocess_fscan_data.sh

for FILE in `ls $FASTQ_DIR/*fq`; do
	sh 02_process_fscan.sh $FILE
done


python 03_count_assemblies.py

