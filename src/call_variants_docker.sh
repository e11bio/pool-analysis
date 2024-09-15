#!/bin/bash
#
# Make combined reference fasta files from all vectors, 
# map sequencing reads to them, and compute variant balance

#########
# Set script parameters here
INPUT_DIR="/mnt/c/Users/kathe/code/pool-analysis/data/len_filt_trimmed_btwn_itrs"
OUTPUT_DIR="/mnt/c/Users/kathe/code/pool-analysis/data/len_filt_trimmed_btwn_itrs/clair3_docker" 
COMBO_REF="combined_reference.fasta"
INPUT_BAM="mapped_to_combo_ref_sorted.bam"
MODEL="../data/r1041_e82_400bps_sup_v420"         # e.g. r941_prom_hac_g360+g422
GFF_PATH="../data/CAG-FLEX-OLLAS_c3_contig_manual_gff.gff"
# parameters for filtering with bcftools after clair3 run; 2/true are good defaults
MIN_SUPPORTING_READS=2 # set to 0 for no filtering
REQUIRE_FILTER_PASS=true # set to true to exclude variants marked LowQual

mkdir -p $OUTPUT_DIR
cp -r $MODEL $INPUT_DIR
MODEL_BASENAME=$(basename "$MODEL")


docker run -it \
  -v ${INPUT_DIR}:${INPUT_DIR} \
  -v ${OUTPUT_DIR}:${OUTPUT_DIR} \
  hkubal/clair3:latest \
  /opt/bin/run_clair3.sh \
  --bam_fn=${INPUT_DIR}/${INPUT_BAM} \
  --ref_fn=${INPUT_DIR}/${COMBO_REF} \
  --threads=8 \
  --platform="ont" \
  --include_all_ctgs \
  --haploid_sensitive \
  --no_phasing_for_fa \
  --model_path=${INPUT_DIR}/${MODEL_BASENAME} \
  --output=${OUTPUT_DIR}

rm -rf ${INPUT_DIR}/${MODEL_BASENAME}

gunzip ${OUTPUT_DIR}/merge_output.vcf
if [ "$REQUIRE_FILTER_PASS" = true ]; then
  filt_str="FILTER='PASS'"
else
  filt_str=""
fi

bcftools view -i "FORMAT/AD[0:1]>=${MIN_SUPPORTING_READS} & $filt_str" ${OUTPUT_DIR}/merge_output.vcf > ${OUTPUT_DIR}/filtered.vcf

python annotate_variants.py --genome ${INPUT_DIR}/${COMBO_REF} --vcf_in ${OUTPUT_DIR}/filtered.vcf --vcf_out ${OUTPUT_DIR}/annotated.vcf --gff ${GFF_PATH}
