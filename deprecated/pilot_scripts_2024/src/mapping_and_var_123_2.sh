#!/bin/bash
#
# Make combined reference fasta files from all vectors, 
# map sequencing reads to them, and compute variant balance

#########
# Set script parameters here
VECTOR_FASTA_DIR="/Users/kathleen/repos/pool-analysis/240912_plasmid-pilot-data/v123_plasmid_input_seqs_fas/"
READS_TO_MAP="/Users/kathleen/repos/pool-analysis/240912_plasmid-pilot-data/Pooled_library_sequencing__6_samples__Requesting_2_sequencing_runs_each_raw-reads/TWBX96_v123.fastq"
LEFT_TRIMTAG="AGTTACACCACTGGA" # ~150 bp 5' of tag
RIGHT_TRIMTAG="GGCTGGATCGGTCCCGGTGT" # ~150 bp 3' of tag
VALIDATION_SEQ="CGATGTGATGGGCAT" # mneongreen  end
OUTDIR="/Users/kathleen/repos/pool-analysis/240912_plasmid-pilot-data/v123/unfilt_trimmed_150_variable/"
ANNOTATION_CSV="../data/eg_feature_csv.csv" #TODO make optional
TRIM_DESC="var_region" # brief description to be appended to sequenced IDs; no spaces!
MIN_LEN=3900 # minimum length of reads to keep, -1 for no filtering
MAX_LEN=6200 # maximum length of reads to keep, -1 for no filtering

# Alternative script parameters that were used to look at variable region only
#VECTOR_FASTA_DIR="/mnt/c/Users/kathe/Downloads/957745_FASTA_FILES/957745_FASTA_FILES/"
#READS_TO_MAP="/mnt/c/Users/kathe/Downloads/Kathleen_Leeper_AAV_sequencing_pilot_results/Kathleen_Leeper_AAV_sequencing_pilot_results/Leeper_v085.fastq"
#LEFT_TRIMTAG="AAGGAATTCTTACTT" # ~150bp 3' of tag
#RIGHT_TRIMTAG="TGATCCCGGCGGCGG" # ~150bp 5' of tag
#VALIDATION_SEQ="TGATTATCGATAAGCTTGACCTGGT" # 3' barcode flank
#OUTDIR="/mnt/c/Users/kathe/code/pool_analysis/data/unfilt_trimmed_150bp_around_variable/"
#TRIM_DESC="150bp_around_variable"
#MIN_LEN=-1
#MAX_LEN=-1

#########

# Create output directory if it does not already exist
mkdir -p $OUTDIR

# Make combined reference fasta files from all vectors
python make_combined_ref.py --fasta_dir $VECTOR_FASTA_DIR --left_trimtag $LEFT_TRIMTAG \
    --right_trimtag $RIGHT_TRIMTAG --validation_seq "$VALIDATION_SEQ" \
    --outname ${OUTDIR}/combined_reference --trim_desc $TRIM_DESC --annotation_csv $ANNOTATION_CSV

# Make fasta index and ONT index 
samtools faidx ${OUTDIR}/combined_reference.fasta
minimap2 -x map-ont -d ${OUTDIR}/combined_reference.mmi ${OUTDIR}/combined_reference.fasta

# Length filter, map, convert to bam, sort, and index
len_filt=${OUTDIR}/len_filt_${MIN_LEN}_${MAX_LEN}.fastq
seqkit seq --min-len $MIN_LEN --max-len $MAX_LEN -g < $READS_TO_MAP > $len_filt
minimap2 --secondary=no -a ${OUTDIR}/combined_reference.mmi $len_filt > ${OUTDIR}/mapped_to_combo_ref.sam

samtools view -bo ${OUTDIR}/mapped_to_combo_ref.bam ${OUTDIR}/mapped_to_combo_ref.sam
samtools sort ${OUTDIR}/mapped_to_combo_ref.bam -o ${OUTDIR}/mapped_to_combo_ref_sorted.bam
samtools index ${OUTDIR}/mapped_to_combo_ref_sorted.bam

# Clean up unused files
rm ${OUTDIR}/mapped_to_combo_ref.sam ${OUTDIR}/mapped_to_combo_ref.bam

# Make csv of variant balance
python variant_balance.py --ref ${OUTDIR}/combined_reference.fasta \
    --bam ${OUTDIR}/mapped_to_combo_ref_sorted.bam --out ${OUTDIR}/variant_balance_${TRIM_DESC}.csv



