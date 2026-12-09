# Archived: map-to-reference balance counting

These two scripts are kept for reference and for reproducing older results. **Do not use
them to measure library balance.** For that, use [`barcode_balance/`](../barcode_balance),
which assigns each read by a short sequence unique to one variant.

## Why they were archived

`mapping_and_var_balance.sh` maps reads to full-length between-ITR references with minimap2
and then counts, per reference, with `variant_balance.py`. For a library whose members
differ only in a small window, that does not work:

* In pool 251013 the 18 references are 99.92-100% identical to one another across the region
  that aligns, and the barcode window is 106-223 bp of a ~5,609 bp reference. **96-98% of what
  is aligned carries no information about which variant a read came from**, so the
  best-scoring reference is close to arbitrary.
* Checked against reads whose variant is unambiguous: of 1,923 reads carrying exactly one
  unique signature, only 37% received a primary alignment to the matching reference. 1,143
  of 3,000 reads were assigned to a plasmid that is not in the pool at all.
* `variant_balance.py` counts alignments per reference with pysam `count()`, which includes
  supplementary alignments, and `--secondary=no` does not suppress those. 3,000 reads
  produced 4,352 alignments, so the totals exceed the number of reads.

## This also affects mutation calling in the barcode window

Mapping to a combined reference of near-identical variants puts the wrong reads under each
reference, so the pileups are not what they claim to be. On the same 3,000 reads, **75% sat
in a pileup for a variant they did not come from**, and every reference's pileup was mostly
foreign reads:

| reference | reads with a clear signature | from this variant | foreign |
|---|---|---|---|
| pAAV-CAG-eGFP-AU5 | 1,130 | 0 | 100% |
| pAAV-CAG-eGFP-HA | 224 | 48 | 79% |
| pAAV-CAG-eGFP-NWS | 290 | 78 | 73% |
| pAAV-CAG-eGFP-E2 | 122 | 69 | 43% |

Outside the barcode window the references are near-identical, so a misassigned read still
aligns correctly there and calls in the backbone, promoter and eGFP are largely unaffected.
Inside the barcode window the pileup is mostly other variants' sequence, so calls there are
artifacts. That window is the part of this library anyone cares about.

Issue #5, "Allow for mutation calling with a single reference (rather than with a combined
reference)", is the fix: call each sample against its own reference rather than against all
18 at once.

Caveat on these figures: six of the 18 references were unavailable, so the checks ran against
12 pool references plus 2 non-pool contigs. They demonstrate the failure mode rather than
reproducing any particular published run.

The variable-region parameters commented out inside `mapping_and_var_balance.sh` do not have
the balance problem, because there the reference is the discriminating sequence. That is how
`examples/multibit/variant_balance_var_region.csv` was produced.

## If you still need the mapping steps

[`src/call_variants_docker.sh`](../src/call_variants_docker.sh) and
[`src/annotate_variants.py`](../src/annotate_variants.py) expect a combined reference and a
sorted BAM, and the first half of `mapping_and_var_balance.sh` is still how those are built.
Run it for that if you must, read the section above before trusting anything it calls in the
barcode window, and prefer a single reference per sample.
