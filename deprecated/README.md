# Archived: the map-to-reference pipeline

Everything here maps reads to a *combined* reference built from all variants at once, then
counts or calls against it. That design does not work for a library whose members differ only
in a small window, which is what this repo is mostly used for. The scripts are kept so older
results can be reproduced and so the working parts can be reused.

For library balance, use [`barcode_balance/`](../barcode_balance), which assigns each read by
a short sequence unique to one variant.

| File | Was used for |
|---|---|
| `mapping_and_var_balance.sh` | Build the combined reference, map reads, count per reference |
| `make_combined_ref.py` | Build the combined reference and its GFF |
| `variant_balance.py` | Count reads per reference (library balance) |
| `call_variants_docker.sh` | Call mutations with clair3 against the combined reference |
| `annotate_variants.py` | Annotate called variants with feature and type |
| `scratch/clair3.sh` | Scratch version of the clair3 step |

## Why balance counting fails

* In pool 251013 the 18 references are 99.92-100% identical across the region that aligns, and
  the barcode window is 106-223 bp of a ~5,609 bp reference. **96-98% of what is aligned carries
  no information about which variant a read came from**, so the best-scoring reference is close
  to arbitrary.
* Checked against reads whose variant is unambiguous: of 1,923 reads carrying exactly one unique
  signature, only 37% received a primary alignment to the matching reference. 1,143 of 3,000
  reads were assigned to a plasmid that is not in the pool at all.
* `variant_balance.py` counts alignments per reference with pysam `count()`, which includes
  supplementary alignments, and `--secondary=no` does not suppress those. 3,000 reads produced
  4,352 alignments, so the totals exceed the number of reads.

## Why mutation calling is affected in the barcode window

The same misassignment puts the wrong reads under each reference. On the same 3,000 reads,
**75% sat in a pileup for a variant they did not come from**, and every reference's pileup was
mostly foreign reads:

| reference | reads with a clear signature | from this variant | foreign |
|---|---|---|---|
| pAAV-CAG-eGFP-AU5 | 1,130 | 0 | 100% |
| pAAV-CAG-eGFP-HA | 224 | 48 | 79% |
| pAAV-CAG-eGFP-NWS | 290 | 78 | 73% |
| pAAV-CAG-eGFP-E2 | 122 | 69 | 43% |

Outside the barcode window the references are near-identical, so a misassigned read still aligns
correctly there and calls in the backbone, promoter and eGFP are largely unaffected. Inside the
barcode window the pileup is mostly other variants' sequence, so calls there are artifacts. That
window is the part of this library anyone cares about.

Issue #5, "Allow for mutation calling with a single reference (rather than with a combined
reference)", is the fix: call each sample against its own reference. Until that exists, there is
no mutation-calling path in this repo that is safe to use on a pooled near-identical library.

## What is still reusable

* `make_combined_ref.py` trims and assembles references correctly; it is the *combining* that
  causes the problem, not the trimming.
* `annotate_variants.py` annotates a VCF against a GFF and does not care how the VCF was made.
* The variable-region parameters commented out inside `mapping_and_var_balance.sh` do not have
  the balance problem, because there the reference is the discriminating sequence. That is how
  `examples/multibit/variant_balance_var_region.csv` was produced.
* Mapping a single sample to its own single reference is fine. It is mapping to 18 near-identical
  references at once that is not.

## Caveat on these figures

Six of the 18 references were unavailable, so the checks ran against 12 pool references plus 2
non-pool contigs. They demonstrate the failure mode rather than reproducing any particular run.
