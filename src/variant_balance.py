import pysam
from Bio import SeqIO
import pandas as pd
import click


@click.command()
@click.option("--ref", required=True, help="reference fasta file")
@click.option("--bam", required=True, help="bam file")
@click.option("--out", required=True, help="output file name (csv)")
def compute_variant_balance(ref: str, bam: str, out: str) -> None:
    """
    Compute number/percent of reads mapping to each reference sequence of interest.
    This allows us to see e.g. balance of different variants in a variant library.

    Parameters:
    ref: path to reference fasta file
    bam: path to bam file
    out: path to output file (csv)

    output csv will include read counts and percents for each sequence (unique ID) in the reference fasta file
    """
    bam_read = pysam.AlignmentFile(bam, "rb")
    ref = SeqIO.parse(ref, "fasta")
    vector_ids = [seq.id for seq in ref]
    vector_counts = []
    for vector_id in vector_ids:
        vector_counts.append(bam_read.count(vector_id))
    output = pd.DataFrame({"vector": vector_ids, "counts": vector_counts}).sort_values("vector")
    output["percent"] = 100 * output["counts"] / output["counts"].sum()
    output.to_csv(out, index=False)


if __name__ == "__main__":
    compute_variant_balance()
