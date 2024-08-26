import pysam
from Bio import SeqIO
import pandas as pd


def make_counts(ref, bam):
    bam_read = pysam.AlignmentFile(bam, "rb")    
    ref = SeqIO.parse(ref, "fasta")
    vector_ids = [seq.id for seq in ref]
    vector_counts = []
    for vector_id in vector_ids:
        vector_counts.append(bam_read.count(vector_id))
    return pd.DataFrame({"vector": vector_ids, "counts": vector_counts})


v1 = make_counts("../data/957745_vectors_trimmed_btwn_itrs.fasta", 
                 "../data/lenfilt_vs_combo-ref-btwn-itrs_sorted.bam")
v2 = make_counts("../data/957745_vectors_150bp_around_variable.fasta",
                 "../data/unfilt_vs_combo-ref-150bp-variable_sorted.bam")
v1["vector"] = v1["vector"].str.split("contig").str[0] + "contig"
v2["vector"] = v2["vector"].str.split("contig").str[0] + "contig"

pd.merge(v1, v2, on="vector", how="outer", suffixes=["_method1", "_method2"]
         ).to_csv("../data/variant_balance.csv", index=False)

