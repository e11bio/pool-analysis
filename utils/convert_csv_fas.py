import argparse
import os
import csv
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# This script converts a CSV file to a FASTA file.
# The CSV file should have two columns: one for the sequence names and one for the sequences.
# The script will create a new directory to store the output files, with the same name as the input file but without the .csv extension.
# The script will also create a new directory to store the output files, with the same name as the input file but without the .csv extension.   
# This is a goofy hack around that the original script wasn't, I believe, intended to use multiple sequences per file. 

def main():
    parser = argparse.ArgumentParser(description="Process CSV files to FASTA.")
    parser.add_argument("filename", help="Input CSV file")
    parser.add_argument("-d", "--directory", help="Output directory (relative to current location)")
    parser.add_argument("-n", "--name_column", type=int, default=0, help="Column index for sequence names (0-based)")
    parser.add_argument("-s", "--seq_column", type=int, default=1, help="Column index for sequences (0-based)")
    
    args = parser.parse_args()
    
    input_file = args.filename
    if args.directory:
        output_dir = args.directory
    else:
        output_dir = f"{os.path.splitext(input_file)[0]}_fas"
    
    os.makedirs(output_dir, exist_ok=True)
    
    with open(input_file, 'r') as csvfile:
        csvreader = csv.reader(csvfile)
        for row in csvreader:
            if len(row) > max(args.name_column, args.seq_column):
                name = row[args.name_column]
                sequence = row[args.seq_column]
                
                sanitized_id = ''.join(c if c.isalnum() else '_' for c in name)
                record = SeqRecord(Seq(sequence), id=sanitized_id, description=name)
                
                output_file = os.path.join(output_dir, f"{sanitized_id}.fa")
                SeqIO.write(record, output_file, "fasta")
                print(f"Saved {output_file}")

    print(f"All sequences have been saved as individual .fa files in {output_dir}.")

if __name__ == "__main__":
    main()