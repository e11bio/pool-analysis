outdir="../data/clair3_test4"

run_clair3.sh \
  --bam_fn=../data/lenfilt_vs_combo-ref-btwn-itrs-origOLLAS_sorted.bam \
  --ref_fn=../data/957745_vectors_trimmed_btwn_itrs_origOLLAS.fasta \
  --threads=8 \
  --platform="ont" \
  --include_all_ctgs \
  --haploid_sensitive \
  --no_phasing_for_fa \
  --model=../data/r1041_e82_400bps_sup_v420 \
  --output=$outdir        

gunzip $outdir/merge_output.vcf
bcftools view -i 'FORMAT/AD[0:1]>=2' -f PASS $outdir/merge_output.vcf > $outdir/filtered_min2_pass.vcf
