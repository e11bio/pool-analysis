# 2024 pilot scripts, rescued from untracked folders

Thirteen scripts that existed only on one disk. None of them appeared in any
commit on any branch, so a `git clean` would have destroyed them. They are
here to be preserved, not because they are maintained: nothing below has been
run, reviewed or tested as part of putting it in git.

Paths are kept as they were, relative to the repository root, so each file
still says where it came from. The originals are still in place in those
untracked folders.

## Why they are under `deprecated/`

Most of them drive the map-to-combined-reference pipeline that
[`../README.md`](../README.md) archives, or feed data into it. That approach
is not reliable for a pooled library of near-identical references, so none of
this is a starting point for new work. The two plotting scripts are here for
the same reason: they plot the output of that pipeline.

## What is here

| Script | What it appears to do |
|---|---|
| `src/GPWNPC_results_1_1.sh` | Mapping and variant balance for one GPWNPC run |
| `src/mapping_and_var_123_2.sh` | The same, for the v123 pool |
| `src/v123_mapping_balance.sh` | The same, another v123 variation |
| `src/g11_test.sh`, `src/g44_test.sh` | Per-sample test runs of that pipeline |
| `src/clair3_docker.sh` | Clair3 variant calling in Docker |
| `240912.../convert_csv_fas.py` | CSV to FASTA. Differs from the tracked `utils/convert_csv_fas.py` |
| `240912.../convert_csv_individual_fas.sh` | CSV to one FASTA per record |
| `test_data/convert_csv_individual_fas.sh` | A different, shorter version of the same idea |
| `test_data/convert_csv_to_fas.sh` | CSV to a single FASTA |
| `240912.../plot_variation_output.py` | Count-distribution histograms, like `utils/count_distribution_plots.py` |
| `240912.../temp_plot_hold.py` | A scratch copy of the same plotting code |
| `240925.../analysis/test.py` | A scratch analysis one-off |

The "what it appears to do" column is read off the scripts, not verified by
running them. 🤖

## What is not here

The data those scripts read: roughly 1.4 GB of fastq, bam and CSV files in
the same untracked folders. That stays out of git, and `*.fastq` is ignored
by `.gitignore` anyway.
