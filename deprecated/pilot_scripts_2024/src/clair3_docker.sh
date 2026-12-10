#!/bin/bash
#
# Make combined reference fasta files from all vectors, 
# map sequencing reads to them, and compute variant balance

#########
INPUT_DIR="/Users/kathleen/repos/pool-analysis/src/"
OUTPUT_DIR="/Users/kathleen/repos/pool-analysis/test_data/"
# Set script parameters here
OUTDIR="/Users/kathleen/repos/pool-analysis/test_data/unfilt_trimmed_btwn_itrs/clair3/"
OUTPUT_DIR="/Users/kathleen/repos/pool-analysis/test_data/unfilt_trimmed_btwn_itrs/clair3/"
INPUT_BAM="/Users/kathleen/repos/pool-analysis/test_data/unfilt_trimmed_btwn_itrs/mapped_to_combo_ref_sorted.bam"
COMBO_REF="/Users/kathleen/repos/pool-analysis/test_data/unfilt_trimmed_btwn_itrs/combined_reference.fasta"
CLAIR3_MODEL="/Users/kathleen/repos/pool-analysis/test_data/r1041_e82_400bps_sup_v420"
CLAIR3_ENV="clair3" # conda environment with clair3 installed

# parameters for filtering with bcftools after clair3 run; 2/true are good defaults
MIN_SUPPORTING_READS=2 # set to 0 for no filtering
REQUIRE_FILTER_PASS=true # set to true to exclude variants marked LowQual
#########

eval "$(conda shell.bash hook)" # make conda work in bash scripts
# conda activate $CLAIR3_ENV # clair3 needs its own environment
docker run -it \
  -v ${INPUT_DIR}:${INPUT_DIR} \
  -v ${OUTPUT_DIR}:${OUTPUT_DIR} \
  hkubal/clair3:latest \
  /opt/bin/run_clair3.sh \
  --bam_fn=$INPUT_BAM \
  --ref_fn=$COMBO_REF \
  --threads=8 \
  --platform="ont" \
  --include_all_ctgs \
  --haploid_sensitive \
  --no_phasing_for_fa \
  --model=$CLAIR3_MODEL \
  --output=$OUTDIR        

conda activate pool_analysis # go back to normal conda environment for other processing
gunzip $OUTDIR/merge_output.vcf
if [ "$REQUIRE_FILTER_PASS" = true ]; then
  filt_str="FILTER='PASS'"
else
  filt_str=""
fi

bcftools view -i "FORMAT/AD[0:1]>=${MIN_SUPPORTING_READS} & $filt_str" $OUTDIR/merge_output.vcf > $OUTDIR/filtered.vcf
45