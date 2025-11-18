
LIBS=( "lib1" "lib2" ) 
NGS_DIR="raw_ngs_files"
FASTA_DIR="fasta_splits"

for LIB in "${LIBS[@]}"; do
	BAMFILE=$NGS_DIR/$LIB-hifi_reads.bam
	echo Splitting $BAMFILE
	samtools fasta $BAMFILE | split -l 200000 - $FASTA_DIR/"$LIB"_ --numeric-suffixes --additional-suffix=.fa
done
