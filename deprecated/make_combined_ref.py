import click
import pathlib
from Bio import SeqIO, SeqRecord
from typing import Optional
import pandas as pd


def make_gff(
    orig_annotations: pd.DataFrame,
    old_id: str,
    new_id: str,
    left_trimloc: int,
    right_trimloc: int,
    rc: bool,
    orig_len: int,
) -> pd.DataFrame:
    """
    Given dataframe of annotations in original coordinates,
    convert to gff-format csv in new coordinates after trimming
    Note: processes one sequence ID at a time

    Parameters:
    orig_annotations: dataframe of annotations in original coordinates
        columns = ["Feature_name", "seqid", "start", "end", "strand", "feature"]
    old_id: id of sequence in orig_annotations to be trimmed
    new_id: id of sequence after trimming (i.e., with a trim description appended)
    left_trimloc: start location of left_trimtag in original coordinates
        (standard python location convention for start: 0-based, inclusive)
    right_trimloc: end location of right trimtag in original coordinates
        (standard python location convention for end: 1-based, exclusive)
    rc: whether the sequence was reverse complemented
    orig_len: length of sequence before trimming.
    """
    gff = orig_annotations[orig_annotations["seqid"] == old_id].copy()
    gff["seqid"] = new_id
    # Recall that gff cordinates are 1-based and inclusive at both start and end
    if rc:
        # Reverse complement start, end, and strand of features if necessary
        # Note that sequences can be strand "+", "-", or "." (unstranded)
        mask_plus = gff["strand"] == "+"
        mask_minus = gff["strand"] == "-"
        gff.loc[mask_plus, "strand"] = "-"
        gff.loc[mask_minus, "strand"] = "+"
        new_start = orig_len - gff["end"] + 1
        gff["end"] = orig_len - gff["start"] + 1
        gff["start"] = new_start
    gff["score"] = "."
    gff["phase"] = "."
    gff["attributes"] = "NAME=" + gff["Feature_name"]
    gff["source"] = "MANUAL_ANNOT"
    # Trimming the coordinates
    if left_trimloc <= right_trimloc:
        # Easy case (no wraparound): just subtract left_trimloc from start and end
        # And remove features outside of the trimmed region
        gff["start"] = (gff["start"] - left_trimloc).clip(lower=1)
        gff["end"] = (gff["end"] - left_trimloc).clip(upper=right_trimloc - left_trimloc)
        gff = gff[(gff["end"] >= 1) & (gff["start"] <= (right_trimloc - left_trimloc))].copy()
    else:
        # Harder case: wraparound
        after_left = gff["start"] > left_trimloc
        before_right = gff["end"] <= right_trimloc
        gff.loc[after_left, "start"] = gff["start"] - left_trimloc
        gff.loc[after_left, "end"] = gff["end"] - left_trimloc
        gff.loc[before_right, "start"] = gff["start"] + orig_len - left_trimloc
        gff.loc[before_right, "end"] = gff["end"] + orig_len - left_trimloc
        gff = gff[after_left | before_right].copy()
    return gff[["seqid", "source", "feature", "start", "end", "score", "strand", "phase", "attributes"]]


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
    help="right boundary of desired sequence; this subsequence and everything to its left",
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
@click.option(
    "--annotation_csv",
    required=False,
    help="If desired, csv of features for each input sequence to convert to trimmed gff",
)
@click.option("--trim_desc", default="trimmed", help="string description of how vectors are trimmed")
@click.option("--outname", required=True, help="path to output fasta file/gff file (no extension)")
@click.option("--circular/--linear", default=True, help="linear or circular vectors")
def make_combined_reference(
    fasta_dir: str,
    left_trimtag: str,
    right_trimtag: str,
    validation_seq: str,
    annotation_csv: Optional[str],
    trim_desc: str,
    outname: str,
    circular: bool,
) -> None:
    """
    Given a directory of (vector) fasta files, trim each to desired region
    and combine into a single reference fasta file/
    Optionally, also produces annotation gff file for combined reference.

    Parameters:
    fasta_dir: path to directory with vector fasta files
    left_trimtag: sequence for left boundary of desired sequence (inclusive)
    right_trimtag: sequence for right boundary of desired sequence (inclusive)
    validation_seq: subsequence expected to be present in every trimmed sequence
        if no check is desired, leave to its default value of "" (empty string)
    annotation_csv (optional): path to csv with features for each input sequence
        if provided, will be converted to gff
    trim_desc: description of how vectors are trimmed (will be appended to IDs in output fasta)
    outname: path to output fasta file
    circular (bool): is the vector circular?
        If linear, we require sequence of interest to be between left_trimtag and right_trimtag
        If circular, we allow it to be flanking left_trimtag and right_trimtag

    Writes combined reference to a fasta file (one record per trimmed vector)
    If annotation_csv is provided, writes gff file with features for each trimmed vector
    """
    out_seqrecs = []
    gff = []
    if annotation_csv is not None:
        annotation_csv = pd.read_csv(annotation_csv)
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
        rc = False
        if left_loc == -1:
            # If we don't find trimtag, try the reverse complement
            untrimmed_seq = untrimmed_seq.reverse_complement()
            rc = True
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
        if annotation_csv is not None:
            gff.append(
                make_gff(
                    annotation_csv,
                    in_seqrec.id,
                    new_id,
                    left_loc,
                    right_loc + len(right_trimtag),
                    rc,
                    len(untrimmed_seq),
                )
            )

    SeqIO.write(out_seqrecs, outname + ".fasta", "fasta")
    if annotation_csv is not None:
        with open(outname + ".gff", "a") as fh:
            fh.write("##gff-version 3\n")
        pd.concat(gff).to_csv(outname + ".gff", sep="\t", header=False, index=False, mode="a")


if __name__ == "__main__":
    make_combined_reference()
