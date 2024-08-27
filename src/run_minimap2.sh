python make_combined_ref.py --fasta_dir /mnt/c/Users/kathe/Downloads/957745_FASTA_FILES/957745_FASTA_FILES/ --left_trimtag GCGGCCGCACGCGAA --right_trimtag GGACCGAGCGGCCGC --outname ../data/957745_vectors_trimmed_btwn_itrs.fasta --trim_desc btwn_itrs
python make_combined_ref.py --fasta_dir /mnt/c/Users/kathe/Downloads/957745_FASTA_FILES/957745_FASTA_FILES/ --left_trimtag AAGGAATTCTTACTT --right_trimtag TGATCCCGGCGGCGG --outname ../data/957745_vectors_150bp_around_variable.fasta --trim_desc 150bp_around_variable

# Make minimap2 indexes for the 3 reference options
# 1) Combined reference from all vectors, trimmed between ITRs
# 2) Combined reference from all vectors, trimmed to ~150bp region including variable region of tag
# 3) Singel reference, the full length "assembly-1" provided by Plasmidosaurus
minimap2="/mnt/c/Users/kathe/code/minimap2/minimap2"
$minimap2 -x map-ont -d ../data/957745_vectors_trimmed_btwn_itrs.mmi ../data/957745_vectors_trimmed_btwn_itrs.fasta
$minimap2 -x map-ont -d ../data/957745_vectors_150bp_around_variable.mmi ../data/957745_vectors_150bp_around_variable.fasta
$minimap2 -x map-ont -d ../data/CY2CXB_6_assembly-1_Leeper_v085.mmi /mnt/c/Users/kathe/Downloads/Kathleen_Leeper_AAV_sequencing_pilot_results/Kathleen_Leeper_AAV_sequencing_pilot_results/CY2CXB_6_assembly-1_Leeper_v085.fasta

# Try a few diffect mapping options
# Can use the 3 possible reference above
# Can map length-filtered or unfiltered reads
# Can include secondary alignments, or not (Not including makes most sense for a count; 
$minimap2 --secondary=no -a ../data/957745_vectors_trimmed_btwn_itrs.mmi /mnt/c/Users/kathe/Downloads/Kathleen_Leeper_AAV_sequencing_pilot_results/Kathleen_Leeper_AAV_sequencing_pilot_results/Leeper_v085.fastq  > ../data/unfilt_vs_combo-ref-btwn-itrs.sam
$minimap2 --secondary=no -a ../data/957745_vectors_trimmed_btwn_itrs.mmi /mnt/c/Users/kathe/Downloads/Kathleen_Leeper_AAV_sequencing_pilot_results/Kathleen_Leeper_AAV_sequencing_pilot_results/Leeper_v085_3900-4200.fastq  > ../data/lenfilt_vs_combo-ref-btwn-itrs.sam
$minimap2 --secondary=yes -a ../data/957745_vectors_trimmed_btwn_itrs.mmi /mnt/c/Users/kathe/Downloads/Kathleen_Leeper_AAV_sequencing_pilot_results/Kathleen_Leeper_AAV_sequencing_pilot_results/Leeper_v085_3900-4200.fastq  > ../data/lenfilt_vs_combo-ref-btwn-itrs_withsecondary.sam

$minimap2 --secondary=no -a ../data/957745_vectors_150bp_around_variable.mmi /mnt/c/Users/kathe/Downloads/Kathleen_Leeper_AAV_sequencing_pilot_results/Kathleen_Leeper_AAV_sequencing_pilot_results/Leeper_v085.fastq  > ../data/unfilt_vs_combo-ref-150bp-variable.sam
$minimap2 --secondary=no -a ../data/957745_vectors_150bp_around_variable.mmi /mnt/c/Users/kathe/Downloads/Kathleen_Leeper_AAV_sequencing_pilot_results/Kathleen_Leeper_AAV_sequencing_pilot_results/Leeper_v085_3900-4200.fastq  > ../data/lenfilt_vs_combo-ref-150bp-variable.sam
$minimap2 --secondary=yes -a ../data/957745_vectors_150bp_around_variable.mmi /mnt/c/Users/kathe/Downloads/Kathleen_Leeper_AAV_sequencing_pilot_results/Kathleen_Leeper_AAV_sequencing_pilot_results/Leeper_v085_3900-4200.fastq  > ../data/lenfilt_vs_combo-ref-150bp-variable_withsecondary.sam

$minimap2 --secondary=no -a ../data/CY2CXB_6_assembly-1_Leeper_v085.mmi /mnt/c/Users/kathe/Downloads/Kathleen_Leeper_AAV_sequencing_pilot_results/Kathleen_Leeper_AAV_sequencing_pilot_results/Leeper_v085.fastq  > ../data/unfilt_vs_PS-assembly1.sam
$minimap2 --secondary=no -a ../data/CY2CXB_6_assembly-1_Leeper_v085.mmi /mnt/c/Users/kathe/Downloads/Kathleen_Leeper_AAV_sequencing_pilot_results/Kathleen_Leeper_AAV_sequencing_pilot_results/Leeper_v085_3900-4200.fastq  > ../data/lenfilt_vs_PS-assembly1.sam
$minimap2 --secondary=yes -a ../data/CY2CXB_6_assembly-1_Leeper_v085.mmi /mnt/c/Users/kathe/Downloads/Kathleen_Leeper_AAV_sequencing_pilot_results/Kathleen_Leeper_AAV_sequencing_pilot_results/Leeper_v085_3900-4200.fastq  > ../data/lenfilt_vs_PS-assembly1_withsecondary.sam

# For all the above, convert to bam, sort, and index, so we can load into IGV and explore
for FILE in ../data/*.sam; do
    BASENAME=$(basename "$FILE" .sam)

    echo "Processing $BASENAME"
    samtools view -bo "../data/$BASENAME.bam" "$FILE"
    samtools sort "../data/$BASENAME.bam" -o "../data/${BASENAME}_sorted.bam"
    samtools index "../data/${BASENAME}_sorted.bam"
done

# Ultimately, unfilt_vs_combo-ref-150bp-variable and lenfilt_vs_combo-ref-btwn-itrs are what I moved forward with 
