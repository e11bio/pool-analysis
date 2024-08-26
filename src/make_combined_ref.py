import click
import pathlib
from Bio import SeqIO, SeqRecord

@click.command()
@click.option("--fasta_dir", required=True, 
              help="directory with vector fasta files")
@click.option("--left_trimtag", required=True, 
              help="left boundary of desired sequence; include this subsequence and everything to its right")
@click.option("--right_trimtag", required=True, 
              help="right boundary of desired sequence; include this subsequence and everything to its left")
@click.option("--trim_desc", default="trimmed", 
              help="string description of how vectors are trimmed")
@click.option("--outname", required=True,
             help="path to output fasta file")
@click.option('--circular/--linear', default=True, help="linear or circular vectors")
def make_combined_reference(fasta_dir, left_trimtag, right_trimtag, trim_desc, outname, circular):
    out_seqrecs = []
    for fasta in pathlib.Path(fasta_dir).iterdir():
        # Read in fasta file  
        if not fasta.suffix in [".fa", ".fasta"]:
            continue
        in_seqrec = SeqIO.read(fasta, "fasta")
        untrimmed_seq = in_seqrec.seq
        # We want to get everything between the trimtags
        # they can be on either strand
        # since circular DNA has been linearized randomly 
        # what we're interested in may be between or flanking
        left_loc = untrimmed_seq.find(left_trimtag) 
        if left_loc == -1:
            # If we don't find trimtag, try the reverse complement
            untrimmed_seq = untrimmed_seq.reverse_complement()
            left_loc = untrimmed_seq.find(left_trimtag)
            # If we still don't find it, something is wrong
            if left_loc == -1:
                raise ValueError(f"left_trimtag {left_trimtag} not found in {fasta}")
            
        right_loc = untrimmed_seq.find(right_trimtag)
        if right_loc == -1:
            raise ValueError(f"right_trimtag {right_trimtag} not found in {fasta}")
        if left_loc <= right_loc:
            trimmed_seq = untrimmed_seq[left_loc: right_loc + len(right_trimtag)]
        elif circular:
            trimmed_seq = untrimmed_seq[left_loc: ] + untrimmed_seq[: right_loc + len(right_trimtag)]
        else:
            raise ValueError(f"left_trimtag found at {left_loc} which is to the right of {right_loc}")

        #print(fasta, trimmed_seq.find("TCGCCCTTGCTCACCAT"), len(trimmed_seq)) #egfp start test
        print(fasta, trimmed_seq.find("TGATTATCGATAAGCTTGACCTGG"), len(trimmed_seq)) #3' flank
        
        new_id = in_seqrec.id + "_" + trim_desc
        out_seqrecs.append(SeqRecord.SeqRecord(trimmed_seq, id=new_id, name=new_id, description=""))
    SeqIO.write(out_seqrecs, outname, "fasta")


if __name__ == '__main__':
    make_combined_reference()