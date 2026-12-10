# What's in this folder?

The two FASTQ files described below are not stored in this repository (`*.fastq` is ignored by git).

## original_251013_prep.fastq
  These are the sequencing reads from the first prep of 251013: E11 Bio PRISM Plasmids (pAAV-CAG-eGFP). These were obtained in April 2026.

## second_251013_prep.fastq
  These are the sequencing reads from the second prep of 251013: E11 Bio PRISM Plasmids (pAAV-CAG-eGFP). These were obtained in November 2026.

## E11_Bio_only_barcode.fasta
  In order to obtain unique identifying sequences for each of the different barcodes, I put together a FASTA file containing just the region between EGFP and WPRE for each of the 18 different plasmids. I also included the backbone region (WPRE to EGFP, the long way around) as a separate sequence, for negative selection.

## find_unique_naive.py
  This script finds minimal unique substrings across a list of strings. A substring of strings[i] is unique if it occurs in strings[i] and in no other string. It is minimal if removing a character from either end makes it non-unique. Method: iterate over strings and characters, check uniqueness. Pure Python, no dependencies.

  Summary: this script finds unique identifying sequences for each barcode (and the backbone), and checks to make sure these sequences are not found in any other barcode or the backbone. The output is a yml file called output.yml. The length of the substrings is set by modifying the script, I have set the length parameters to what I used to analyze this pooled library: 20bp minimum, 25bp maximum.

  Usage: python3 find_unique_naive.py /path/to/file/input.fasta
  Accepts input in FASTA format, can use .fa suffix. output.yml is written to the folder the script is run from.

## output.yml
  The output of find_unique_naive.py. This file has been edited to remove all unique sequences corresponding to the backbone, as these are unnecessary to count.

## barcode_counter.py
  This script counts the number of reads that contain unique identifying sequences for each barcode. It also keeps track of reads that have been used more than once. Method: (1) iterate over all reads in a FASTQ file, (2) within iteration 1, iterate over each barcode by going through its associated list of identifying sequences. It checks forward and reverse-complement for each read. Requires yaml and pandas modules.

  Usage: python3 barcode_counter.py
  Looks for output.yml in the same folder that contains barcode_counter.py
  Accepts input in FASTQ format, FASTQs must be in a subfolder named 'input' and end in '.fastq'
  A CSV containing the count results is created in a subfolder named 'output', which the script creates if it doesn't exist.
  You can change input and output folders by editing output.yml

  The output CSV includes two columns: 'Count'- number of reads that contain an identifying sequence corresponding to a barcode, 'Read hits that...previously'- if a read is counted for the current barcode and at least one previous barcode, it will add to this column. The top barcode will always have a 0 for this column, because every read hit to the top barcode has not been counted before.

## dna.py
  Reverse complement, used by both scripts. They have to agree on it: find_unique_naive.py rejects a candidate signature that appears in another reference or in that reference's reverse complement, and barcode_counter.py then searches reads on both strands. The logic used to be written out twice, and the two copies disagreed, so every reverse-strand read went uncounted. No dependencies. Both scripts import it, so run them from this folder.
