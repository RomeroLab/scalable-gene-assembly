
OUTDIR=processed_reads/kyang_facs4/negatives

conda activate pbmm2_170
python 01_align_ngs_reads.py \
    --input_dir raw_sequencing_files/facs4 \
    --reference_fasta ../../data/fastas/kyang_negatives.fasta \
    --output_dir $OUTDIR/alignments
conda deactivate pbmm2_170

python 02_filter_read_alignments.py \
    --input_dir $OUTDIR/alignments \
    --reference_fasta ../../data/fastas/kyang_negatives.fasta \
    --output_dir $OUTDIR/filtered_reads \
    --config configs/filter_read_alignments.yml

# NOTE: 03_id_mutations.py must be run for every sequence and it takes a long time
# can be run on high throughput computing server for speed

for SEQ_ID in `cat syngfp_negative_seqs.txt`; do
     python 03_id_mutations.py --config configs/id_mutations_kyang_neg.yml --seq_id $SEQ_ID
done

python 04_id_mutated_sequences_onp.py \
    --input_dir $OUTDIR/filtered_reads \
    --mutations_dir $OUTDIR/mutations/facs4 \
    --output_dir $OUTDIR/classified_seqs \
    --flanked_ref_fasta ../../data/fastas/kyang_negatives.fasta \
    --alignments_dir $OUTDIR/alignments
