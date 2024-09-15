# Convert fastq to fasta with some sed magic
sed -n '1~4s/^@/>/p;2~4p' /mnt/c/Users/kathe/Downloads/Kathleen_Leeper_AAV_sequencing_pilot_results/Kathleen_Leeper_AAV_sequencing_pilot_results/Leeper_v085.fastq  > ../data/Leeper_v085.fasta

makeblastdb -in ../data/Leeper_v085.fasta -parse_seqids -dbtype nucl -out ../data/Leeper_v085_blastdb
blastn -query ../data/enhancer_promoter_intron.fasta -db ../data/Leeper_v085_blastdb -outfmt 7 >../data/blast_promoter_enhancer_intron.tsv
blastn -query ../data/egfp.fasta -db ../data/Leeper_v085_blastdb -outfmt 7 >../data/blast_egfp.tsv
blastn -query ../data/loxp.fasta -db ../data/Leeper_v085_blastdb -outfmt 7 >../data/blast_loxp.tsv
blastn -query ../data/lox2272.fasta -db ../data/Leeper_v085_blastdb -outfmt 7 >../data/blast_lox2272.tsv
blastn -query ../data/polya_wpre.fasta -db ../data/Leeper_v085_blastdb -outfmt 7 >../data/blast_polya_wpre.tsv
blastn -query ../data/itr_right.fasta -db ../data/Leeper_v085_blastdb -outfmt 7 >../data/blast_itr_right.tsv
blastn -query ../data/itr_left.fasta -db ../data/Leeper_v085_blastdb -outfmt 7 >../data/blast_itr_left.tsv
