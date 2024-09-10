import pysam
from Bio import SeqIO
import pandas as pd
import click

@click.command()
@click.option("--ref", required=True, help="reference fasta file")
@click.option("--bam", required=True, help="bam file")
@click.option("--outfile", required=True, help="output file name (csv)")
def make_counts(ref, bam, outfile):
    bam_read = pysam.AlignmentFile(bam, "rb")    
    ref = SeqIO.parse(ref, "fasta")
    vector_ids = [seq.id for seq in ref]
    vector_counts = []
    for vector_id in vector_ids:
        vector_counts.append(bam_read.count(vector_id))
    output = pd.DataFrame({"vector": vector_ids, "counts": vector_counts})
    output.to_csv(outfile, index=False)
