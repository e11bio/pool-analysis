import click
from Bio import SeqIO
from Bio import Seq
import pysam
import pandas as pd
import pathlib


def annotate_var(vcf_record: pysam.VariantRecord, genome: dict[str, Seq.Seq], gff: pd.DataFrame, feature_id: str="NAME") -> tuple[str, tuple[str]]:
    """
    A function to annotate a single variant record with its type (noncoding, missense, etc) and feature (e.g. loxP, promoter, etc)
    Returns a tuple of (feature, (tuple of types, one per alt allele))
    
    Parameters:
    vcf_record: a single variant record from a vcf file
    genome: a dictionary of sequence IDs to sequences
    gff: a pandas dataframe of gff annotations
    feature_id: the column name in the gff dataframe that contains the feature name (e.g. "NAME")
    """
    coding = False
    feature = None
    for ind, row in gff[gff["seqid"] == vcf_record.chrom].iterrows():
        if vcf_record.pos >= row["start"] and vcf_record.pos <= row["end"]:
            feature = row[feature_id]
            if row["type"] == "CDS":
                coding = True
            break
    if coding:
        types = ()
        for alt in vcf_record.alts:
            len_diff = len(vcf_record.alts[0]) - len(vcf_record.ref) 
            if len_diff % 3 != 0:
                types+= ("frameshift",)
                continue
            # otherwise translate
            if row["strand"] == "+":
                frame = (row["start"] - 1) % 3  # subtract 1 because coordinates are 1-based in vcf
            elif row["strand"] == "-":
                frame = row["end"] % 3
            else:
                raise ValueError("didn't recognize strand")
            codon_start = ((vcf_record.pos - frame - 1) // 3) * 3 + frame
            mut_pos = vcf_record.pos - codon_start - 1
            orig_codon = genome[vcf_record.chrom][codon_start : codon_start + 3]
            alt_codon = orig_codon[:mut_pos] + vcf_record.alts[0] + orig_codon[mut_pos + len(vcf_record.alts[0]) :]
            if row["strand"] == "-":
                orig_codon = orig_codon.reverse_complement()
                alt_codon = alt_codon.reverse_complement()
            if orig_codon.translate() == alt_codon.translate():
                types += ("synonymous",)
                continue
            elif alt_codon.translate() == "*":
                types += ("nonsense",)
                continue
            else:
                types += ("missense",)
                continue
        return (feature, types)
    else:
        return (feature, ("noncoding",) * len(vcf_record.alts))


def read_gff(gff_fn: str) -> pd.DataFrame:
    """
    Given a gff file, read it into a pandas dataframe; separate attributes into columns

    Parameters:
    gff_fn: path to gff file
    """
    gff_cols = ["seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]
    gff = pd.read_csv(gff_fn, sep="\t", comment="#", header=None, names=gff_cols)

    def _parse_attributes(attrib_str):
        pairs = (item.split("=") for item in str(attrib_str).strip(";").split(";"))
        return {key: value for key, value in pairs}

    attrib_dicts = gff["attributes"].apply(_parse_attributes)

    # split this attributes dictionary into columns
    uniq_keys = {key for key_list in attrib_dicts.apply(lambda x: x.keys()) for key in key_list}
    for key in uniq_keys:
        gff[key] = attrib_dicts.apply(lambda x: x.get(key, pd.NA))

    return gff


def make_summary(vcf_fn: str, summary_fn: str) -> dict[str, int]:
    """
    Given a vcf file, create a summary csv file with one row per variant
    And returns a dictionary with mapping from mutation types (noncoding, missense, etc) to counts
    
    Parameters:
    vcf_fn: path to annotated vcf file (already existant)
    summary_fn: path to output summary csv file to be created 
    """
    vcf = pysam.VariantFile(vcf_fn)
    summary = []
    type_counts = {}
    for rec in vcf:
        mut_types = rec.info.get("TYPE", ("no_type",) * len(rec.alts))
        for ind in range(len(rec.alts)):
            summary.append(
                {
                    "SEQID": rec.chrom,
                    "POS": rec.pos,
                    "REF": rec.ref,
                    "ALT": rec.alts[ind],
                    "FEATURE": rec.info.get("FEATURE", "no_feature"),
                    "TYPE": mut_types[ind],
                    "ALLELE_FRAC": rec.samples[0]["AF"][ind],
                    "READS_SUPPORTING": rec.samples[0]["AD"][ind + 1],
                    "TOTAL_DEPTH": rec.samples[0]["DP"],
                }
            )
            type_counts[mut_types[ind]] = type_counts.get(mut_types[ind], 0) + 1
    pd.DataFrame(summary).sort_values(["SEQID", "POS", "ALT"]).to_csv(summary_fn, index=False)
    return type_counts


@click.command()
@click.option("--genome", required=True, help="fasta file for genome")
@click.option("--vcf_in", required=True, help="name of input vcf")
@click.option("--vcf_out", required=True, help="name of output vcf file")
@click.option("--gff", required=True, help="name of annotation gff file")
def annotate_and_summarize_vcf(genome: str, vcf_in: str, vcf_out: str, gff: str) -> None:
    """
    Given an input vcf file and corresponding genome & annotation gff file, 
    annotate mutations in the vcf by which feature they are within
    and by type (noncoding, misense, nonsense, frameshift, or synonymous)
    Write out results as a vcf, and a summary csv file; and print features of each type to stdout

    Parameters:
    genome: path to genome fasta file 
    vcf_in: path to input vcf file; generally output of clair3 (with potential post-filtering with bcftools)
    vcf_out: path to output (annotated) vcf file 
    gff: path to gff file with genome annotations
    """
    genome = list(SeqIO.parse(genome, "fasta"))
    genome = dict([(elt.id, elt.seq) for elt in genome])
    in_vcf = pysam.VariantFile(vcf_in)
    gff_parsed = read_gff(gff)

    gff_parsed["start"] = gff_parsed["start"].astype("Int64")
    gff_parsed.sort_values("start", inplace=True)
    in_vcf.header.info.add(
        "TYPE",
        number="A",
        type="String",
        description="noncoding/synonymous/missense/nonsense/frameshift",
    )
    in_vcf.header.info.add(
        "FEATURE",
        number=1,
        type="String",
        description="name of feature where variant occurs",
    )

    out_vcf = pysam.VariantFile(vcf_out, "w", header=in_vcf.header)

    for rec in in_vcf:
        feature, codingtypes = annotate_var(rec, genome, gff_parsed)
        # set info field
        rec.info["TYPE"] = codingtypes
        if feature is not None:
            rec.info["FEATURE"] = "_".join(feature.split())
        out_vcf.write(rec)

    out_vcf.close()
    mut_counts = make_summary(vcf_out, vcf_out.replace(".vcf", "_summary.csv"))

    print("Mutations of each type:")
    for mut_type, count in sorted(mut_counts.items()):
        print(f"{mut_type}: {count}")


if __name__ == "__main__":
    annotate_and_summarize_vcf()
