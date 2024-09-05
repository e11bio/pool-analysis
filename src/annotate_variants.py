import click
from Bio import SeqIO
from Bio import Seq
import pysam
import pandas as pd


def find_orfs(seq: Seq.Seq, min_aa: int = 100) -> list[tuple[int]]:
    # try all the options
    orf_locs = []
    for frame in [0,1,2]:
        translated = seq[frame:].translate()
        orfs = ["M" + elt.split("*")[0] for elt in translated.split("M") if "*" in elt]
        orfs = [orf for orf in orfs if len(orf) >= min_aa]
        print([len(orf) for orf in orfs])
        print([translated.find(orf) * 3 + 1 + frame for orf in orfs])
        translated = seq.reverse_complement()[frame:].translate()
        orfs = ["M" + elt.split("*")[0] for elt in translated.split("M") if "*" in elt]
        orfs = [orf for orf in orfs if len(orf) >= min_aa]
        print([len(orf) for orf in orfs])
        print([translated.find(orf) * 3 + 1 + frame for orf in orfs])
        
        #orfs+ = ["M" + elt.split("*")[0] for elt in translated_rc.split("M") if "*" in elt]
        #print([len(orf) for orf in ])
        #orfs = [orf for orf in orfs if len(orf) >= min_aa]
        ## 1-based indexing
        #orf_locs_frame = [translated.find(orf) * 3 + 1 + frame for orf in orfs]
        #orf_locs += [(loc, loc + len(orf) * 3) for loc, orf in zip(orf_locs_frame, orfs)]
        #print(orfs, orf_locs_frame, [len(orf) for orf in orfs])
    #return sorted(orf_locs)


def annotate_var(vcf_record, genome, gff, feature_id="NAME"):
    coding = False
    feature = None
    if vcf_record.chrom=="CAG-FLEX-GFP-OLLAS_correct_btwn_itrs": print("OLLAS")
    for ind, row in gff[gff["seqid"]==vcf_record.chrom].iterrows():
        if vcf_record.pos >= row["start"] and vcf_record.pos <= row["end"]:
            feature = row[feature_id]
            if row["type"] == "CDS":
                coding=True
            break
    if coding:
        len_diff = len(vcf_record.alts[0]) - len(vcf_record.ref) # only takes first alt allele
        if len_diff % 3 != 0:
            return (feature, "frameshift")
        # otherwise translate
        if row["strand"] == "+":
            frame = (row["start"] - 1) % 3 # subtract 1 because coordinates are 1-based in vcf
        elif row["strand"] == "-":
            frame = row["end"] % 3
        else:
            raise ValueError("didn't recognize strand")
        codon_start = ((vcf_record.pos - frame - 1) // 3) * 3 + frame
        mut_pos = vcf_record.pos - codon_start - 1
        print(mut_pos)
        orig_codon = genome[vcf_record.chrom][codon_start: codon_start + 3]
        alt_codon = orig_codon[:mut_pos] + vcf_record.alts[0] + orig_codon[mut_pos + len(vcf_record.alts[0]):]
        if row["strand"] == "-":
            orig_codon = orig_codon.reverse_complement()
            alt_codon = alt_codon.reverse_complement()
        print(frame, codon_start, orig_codon, alt_codon, orig_codon.translate(), alt_codon.translate())
        if orig_codon.translate() ==  alt_codon.translate():
            return (feature, "synonymous")
        elif alt_codon.translate() == "*":
            return (feature, "nonsense")
        else:
            return (feature, "missense")
    else:
        return (feature, "noncoding")


def read_gff(gff_fn):
    gff = pd.read_csv(
        gff_fn,
        sep="\t",
        comment="#",
        header=None,
        names=("seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"),
    )
    
    def _parse_attributes(attrib_str):
        pairs = (item.split("=") for item in str(attrib_str).strip(";").split(";"))
        return {key: value for key, value in pairs}

    attrib_dicts = gff["attributes"].apply(_parse_attributes)

    # split this attributes dictionary into columns
    uniq_keys = {key for key_list in attrib_dicts.apply(lambda x: x.keys()) for key in key_list}
    for key in uniq_keys:
        gff[key] = attrib_dicts.apply(lambda x: x.get(key, pd.NA))

    return gff


@click.command()
@click.option("--genome", required=True, 
              help="fasta file for genome")
@click.option("--vcf_in", required=True, 
              help="name of input vcf file")
@click.option("--vcf_out", required=True, 
              help="name of output vcf file")
@click.option("--gff", required=True, 
              help="name of annotation gff file")

def annotate_vcf(genome, vcf_in, vcf_out, gff):
    genome = list(SeqIO.parse(genome, "fasta"))
    genome = dict([(elt.id, elt.seq) for elt in genome])
    in_vcf = pysam.VariantFile(vcf_in)
    gff_parsed = read_gff(gff)

    gff_parsed["start"] = gff_parsed["start"].astype("Int64")
    gff_parsed.sort_values("start", inplace=True)
    #in_vcf.header.info.add("FEATURE", number=1, type="String", 
    #                       description="Name of feature where variant appears")
    # TODO make 1 per alt allele rather than only doing 1st   
    in_vcf.header.info.add("TYPE", number=1, type="String", 
                           description="noncoding/synonymous/missense/nonsense/frameshift")
    in_vcf.header.info.add("FEATURE", number=1, type="String", 
                           description="name of feature where variant occurs")

    out_vcf = pysam.VariantFile(vcf_out, 'w', header=in_vcf.header)
    
    find_orfs(genome["CAG-FLEX-GFP-OLLAS_correct_btwn_itrs"])
    for rec in in_vcf:
        feature, codingtype = annotate_var(rec, genome, gff_parsed)
        # set info field
        rec.info["TYPE"] = codingtype
        if feature is not None:
            rec.info["FEATURE"] = "_".join(feature.split())
        out_vcf.write(rec)


if __name__ == "__main__":
    annotate_vcf()