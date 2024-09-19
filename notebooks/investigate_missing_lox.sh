# Remove carriage returns in place (since this file was written out from notebook windows-style returns are messing us up
sed -i 's/\r//g' missing_lox.txt
# awk magic from chatgpt
awk 'NR==FNR {ids[$1]; next} (FNR-1)%4==0 && substr($1,2) in ids {print $0; getline; print; getline; print; getline; print}' missing_lox.txt /mnt/c/Users/kathe/Downloads/Kathleen_Leeper_AAV_sequencing_pilot_results/Kathleen_Leeper_AAV_sequencing_pilot_results/Leeper_v085.fastq > full_length_missing_lox.fastq
minimap2 --secondary=no -a /mnt/c/Users/kathe/code/pool-analysis/data/len_filt_btwn_itr_annot/combined_reference.mmi full_length_missing_lox.fastq >missing_lox_mapped.sam
samtools view -bo missing_lox_mapped.bam missing_lox_mapped.sam
samtools sort missing_lox_mapped.bam -o missing_lox_mapped_sorted.bam
samtools index missing_lox_mapped_sorted.bam
samtools flagstat missing_lox_mapped_sorted.bam >missing_lox_flagstats.txt
