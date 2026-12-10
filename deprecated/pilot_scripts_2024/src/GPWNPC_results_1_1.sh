 #!/bin/bash

# Make combined reference fasta files from all vectors, 
# map sequencing reads to them, and compute variant balance

#########
# Set script parameters here
# these are Katherine's original parameters
# VECTOR_FASTA_DIR="/mnt/c/Users/kathe/Downloads/957745_FASTA_FILES/957745_FASTA_FILES/"
# READS_TO_MAP="/mnt/c/Users/kathe/Downloads/Kathleen_Leeper_AAV_sequencing_pilot_results/Kathleen_Leeper_AAV_sequencing_pilot_results/Leeper_v085_3900-4200.fastq"
# LEFT_TRIMTAG="GCGGCCGCACGCGAA" # directly 3' of left ITR
# RIGHT_TRIMTAG="GGACCGAGCGGCCGC" # directly 5' of right ITR
# VALIDATION_SEQ="TCGCCCTTGCTCACCAT" # EGFP start
# OUTDIR="./data/unfilt_trimmed_btwn_itrs/"
# TRIM_DESC="btwn_itrs" # brief description to be appended to sequenced IDs; no spaces!

#Set script parameters here
## this is our original CAG-GFP sequence! s

VECTOR_FASTA_DIR="/Users/kathleen/repos/pool-analysis/240925_plasmid_pools/GPWNPC_results_1_1_231017_pAAV-CAG-eGFP-short-epitopes_28mer/snapgene_dna/fastas"
READS_TO_MAP="/Users/kathleen/repos/pool-analysis/240925_plasmid_pools/GPWNPC_results_1_1_231017_pAAV-CAG-eGFP-short-epitopes_28mer/GPWNPC_1_1_231017_pAAV-CAG-eGFP-short-epitopes_28mer.fastq"
LEFT_TRIMTAG="tgtagttaatgattaac" # ~beginning of chicken beta actin promoter
RIGHT_TRIMTAG="catgctacttatctac" # ~SV40 signal
VALIDATION_SEQ="GGCCCCGTGCT" # bp 210 of GFP
OUTDIR="/Users/kathleen/repos/pool-analysis/240925_plasmid_pools/GPWNPC_results_1_1_231017_pAAV-CAG-eGFP-short-epitopes_28mer/analysis"
TRIM_DESC="trimmed_around_variable" # brief description to be appended to sequenced IDs; no spaces!


########

# Create output directory if it does not already exist
mkdir -p $OUTDIR
echo "Starting analysis"
# check that all the files exist
if [ ! -d "$VECTOR_FASTA_DIR" ]; then
    echo "Error: VECTOR_FASTA_DIR does not exist."
    exit 1
fi
if [ ! -f "$READS_TO_MAP" ]; then
    echo "Error: READS_TO_MAP does not exist."
    exit 1
fi


# Make combined reference fasta files from all vectors
python make_combined_ref.py --fasta_dir $VECTOR_FASTA_DIR --left_trimtag $LEFT_TRIMTAG \
    --right_trimtag $RIGHT_TRIMTAG --validation_seq "$VALIDATION_SEQ" \
    --outname ${OUTDIR}/combined_reference.fasta --trim_desc $TRIM_DESC

# # Make fasta index and ONT index 
# samtools faidx ${OUTDIR}/combined_reference.fasta
# minimap2 -x map-ont -d ${OUTDIR}/combined_reference.mmi ${OUTDIR}/combined_reference.fasta

# # Map, convert to bam, sort, and index 
# minimap2 --secondary=no -a ${OUTDIR}/combined_reference.mmi $READS_TO_MAP> ${OUTDIR}/mapped_to_combo_ref.sam

# samtools view -bo ${OUTDIR}/mapped_to_combo_ref.bam ${OUTDIR}/mapped_to_combo_ref.sam
# samtools sort ${OUTDIR}/mapped_to_combo_ref.bam -o ${OUTDIR}/mapped_to_combo_ref_sorted.bam
# samtools index ${OUTDIR}/mapped_to_combo_ref_sorted.bam

# # Clean up unused files
# rm ${OUTDIR}/mapped_to_combo_ref.sam ${OUTDIR}/mapped_to_combo_ref.bam

# # Make csv of variant balance
# python variant_balance.py --ref ${OUTDIR}/combined_reference.fasta \
#     --bam ${OUTDIR}/mapped_to_combo_ref_sorted.bam --out ${OUTDIR}/variant_balance_${TRIM_DESC}.csv



