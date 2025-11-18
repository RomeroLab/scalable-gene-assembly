
OUTDIR=processed_reads/uniprot_facs1/library

python 01_align_ngs_reads.py \
    --input_dir raw_sequencing_files/facs1 \
    --reference_fasta ../../data/fastas/uniprot_lib_flanked.fasta \
    --output_dir $OUTDIR/alignments

#python 02_filter_read_alignments.py \
#    --input_dir $OUTDIR/alignments \
#    --reference_fasta ../../data/fastas/uniprot_lib_flanked.fasta \
#    --output_dir $OUTDIR/filtered_reads \
#    --config configs/filter_read_alignments.yml

# NOTE: 03_id_mutations.py must be run for every sequence and it takes a long time
# can be run on high throughput computing server for speed

#for SEQ_ID in `cat uniprot_seqs.txt`; do
#	python 03_id_mutations.py --config configs/id_mutations_facs1_lib.yml --seq_id $SEQ_ID
#done

#python 04_id_mutated_sequences_onp.py \
#    --input_dir $OUTDIR/filtered_reads \
#    --mutations_dir $OUTDIR/mutations/facs1 \
#    --output_dir $OUTDIR/classified_seqs \
#    --flanked_ref_fasta ../data/fastas/uniprot_lib_flanked.fasta \
#    --alignments_dir $OUTDIR/alignments
