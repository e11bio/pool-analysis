import click
import pathlib
from Bio import SeqIO, SeqRecord


@click.command()
@click.option("--fasta_dir", required=True, help="directory with vector fasta files")
@click.option(
    "--left_trimtag",
    required=True,
    help="left boundary of desired sequence; include this subsequence and everything to its right",
)
@click.option(
    "--right_trimtag",
    required=True,
    help="right boundary of desired sequence; include this subsequence and everything to its left",
)
@click.option(
    "--right_trimtag",
    required=True,
    help="right boundary of desired sequence; include this subsequence and everything to its left",
)
@click.option(
    "--validation_seq",
    default="",
    help="to ensure proper trimming, check for presence of this subsequence in each "
    "trimmed sequence and print a warning if not present",
)
@click.option("--trim_desc", default="trimmed", help="string description of how vectors are trimmed")
@click.option("--outname", required=True, help="path to output fasta file")
@click.option("--circular/--linear", default=True, help="linear or circular vectors")
def make_combined_reference(
    fasta_dir: str,
    left_trimtag: str,
    right_trimtag: str,
    validation_seq: str,
    trim_desc: str,
    outname: str,
    circular: bool,
) -> None:
    """
    Given a directory of (vector) fasta files, trim each to desired region
    and combine into a single reference fasta file

    Parameters:
    fasta_dir: path to directory with vector fasta files
    left_trimtag: sequence for left boundary of desired sequence (inclusive)
    right_trimtag: sequence for right boundary of desired sequence (inclusive)
    validation_seq: subsequence expected to be present in every trimmed sequence
        if no check is desired, leave to its default value of "" (empty string)
    trim_desc: description of how vectors are trimmed (will be appended to IDs in output fasta)
    outname: path to output fasta file
    circular (bool): is the vector circular?
        If linear, we require sequence of interest to be between left_trimtag and right_trimtag
        If circular, we allow it to be flanking left_trimtag and right_trimtag

    Writes combined reference to a fasta file (one record per trimmed vector)
    """
    out_seqrecs = []
    for fasta in pathlib.Path(fasta_dir).iterdir():
        # Read in fasta file
        if fasta.suffix not in [".fa", ".fasta"]:
            continue
        in_seqrec = SeqIO.read(fasta, "fasta")
        untrimmed_seq = in_seqrec.seq.upper()
        # We want to get everything between the trimtags
        # they can be on either strand
        # since circular DNA has been linearized randomly
        # what we're interested in may be between or flanking
        left_loc = untrimmed_seq.find(left_trimtag.upper())
        if left_loc == -1:
            # If we don't find trimtag, try the reverse complement
            untrimmed_seq = untrimmed_seq.reverse_complement()
            left_loc = untrimmed_seq.find(left_trimtag.upper())
            # If we still don't find it, something is wrong
            if left_loc == -1:
                raise ValueError(f"left_trimtag {left_trimtag} not found in {fasta}")

        right_loc = untrimmed_seq.find(right_trimtag)
        if right_loc == -1:
            raise ValueError(f"right_trimtag {right_trimtag} not found in {fasta}")
        if left_loc <= right_loc:
            trimmed_seq = untrimmed_seq[left_loc: right_loc + len(right_trimtag)]
        elif circular:
            trimmed_seq = untrimmed_seq[left_loc:] + untrimmed_seq[: right_loc + len(right_trimtag)]
        else:
            raise ValueError(f"left_trimtag found at {left_loc} which is to the right of {right_loc}")

        if trimmed_seq.find(validation_seq.upper()) == -1:
            print(f"Warning: {validation_seq} not found in {fasta}")

        new_id = in_seqrec.id + "_" + trim_desc
        out_seqrecs.append(SeqRecord.SeqRecord(trimmed_seq, id=new_id, name=new_id, description=""))
    SeqIO.write(out_seqrecs, outname, "fasta")


if __name__ == "__main__":
    make_combined_reference()
