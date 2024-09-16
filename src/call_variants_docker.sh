#!/bin/bash
#
# Given combined reference and bam of reads mapped to it
# call mutations with clair3
# filter based on quality + number of supporting reads
# annotate variants based on gff 

#########
# Set script parameters here
# Note: INPUT_DIR and OUTPUT_DIR must be absolute paths
INPUT_DIR="/mnt/c/Users/kathe/code/pool-analysis/data/len_filt_btwn_itr_annot"
OUTPUT_DIR="/mnt/c/Users/kathe/code/pool-analysis/data/len_filt_btwn_itr_annot/clair3_docker" 
# Note: COMBO_REF and INPUT_BAM must be in INPUT_DIR; give filename only (not full path)
COMBO_REF="combined_reference.fasta"
INPUT_BAM="mapped_to_combo_ref_sorted.bam"
# MODEL is path to model directory, can be relative or absolute
MODEL="../data/r1041_e82_400bps_sup_v420" 
# GFF is path to gff file, can be relative or absolute, empty string to skip annotation
GFF_PATH="../data/len_filt_btwn_itr_annot/combined_reference.gff" 
# parameters for filtering with bcftools after clair3 run; 2/true are good defaults
MIN_SUPPORTING_READS=2 # set to 0 for no filtering
REQUIRE_FILTER_PASS=true # set to true to exclude variants marked LowQual

mkdir -p $OUTPUT_DIR
# So docker can access model, temporarily copy into input directory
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
  --model_path=${INPUT_DIR}/"${MODEL_BASENAME}" \
  --output=${OUTPUT_DIR}

rm -rf ${INPUT_DIR}/"${MODEL_BASENAME:?}"

gunzip ${OUTPUT_DIR}/merge_output.vcf
if [ "$REQUIRE_FILTER_PASS" = true ]; then
  filt_str="FILTER='PASS'"
else
  filt_str=""
fi

bcftools view -i "FORMAT/AD[0:1]>=${MIN_SUPPORTING_READS} & $filt_str" ${OUTPUT_DIR}/merge_output.vcf > ${OUTPUT_DIR}/filtered.vcf

if [ -n "${GFF_PATH}" ]; then # GFF path is not empty
    python annotate_variants.py --genome ${INPUT_DIR}/${COMBO_REF} --vcf_in ${OUTPUT_DIR}/filtered.vcf --vcf_out ${OUTPUT_DIR}/annotated.vcf --gff ${GFF_PATH}
fi