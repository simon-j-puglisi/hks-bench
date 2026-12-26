# Notes

## Setup, 2026-12-26
- c8 nodes (carrington-801 checked): 2 x AMD EPYC 7302, 32 cores, 64 threads, 8 NUMA nodes, 256 MiB L3 in 16 parts,
  503 GiB. Same CPU model as in the HKS manuscript, which wrongly calls it a 64-core processor.
- Inputs: chm13v2.0.fa.gz (analysis set) and hg002v1.1.fasta.gz, SHA-1 matching the HKS repository.
- Cliffy 2.0.0, commit 3763529. Needs CMake < 4 (3.28.4 from pip) and `-include cstdint`. Compiled for c8 only.
- The 3 TB nodes ukko2-paavo and ukko2-pekka are on the exclusion list. Do not use without the user's agreement.

## Known Cliffy behaviour, from small local tests
- LCA correct for 26,000 of 26,000 31-mers (4 documents).
- Match lengths are 16-bit: matches longer than 65,535 bases return wrong documents. Cut queries shorter.
- Query memory with 25 documents: 188 bytes per run (full), 236 (taxcomp, 2 columns), 596 (taxcomp, 7 columns).
- Documents are concatenated without separators, so a match can span two of them.

## Predictions for repstats, 2026-12-26, before the run
Scaled from 24 Mbp of bacteria (n = 48.0 M: 46 s, 1.23 GiB, 0.9 GB of disk).

| Set | n | r/n | Peak memory | Time | Disk |
|---|---|---|---|---|---|
| acro | 0.82 G | 0.25-0.5 | 21 GiB | 0.2 h | 16 GB |
| all | 6.2 G | 0.3-0.5 | 160 GiB | 1.7 h | 120 GB |

The whole genome fits a 503 GiB node for querying only if r is below about 2.7 G (r/n below 0.43).

### Outcome, 2026-12-26 (jobs 3524690, 3524691)

| Set | n | r/n | Peak memory | Time |
|---|---|---|---|---|
| acro | 0.82 G | 0.504 | 19.3 GiB | 0.33 h |
| all | 6.23 G | 0.537 | 154 GiB | 4.4 h |

r/n came out above the predicted range for both sets, and both runs took longer than predicted. Memory was close.
With r = 3.34 G the whole genome needs about 586 GiB to query, so it does not fit a 503 GiB node. The five acrocentric
chromosomes need about 72 GiB. Both memory figures are projections from 188 bytes per run.

## Fallback experiment (scripts/fallback.sh), set up 2026-12-26
Question: does labelling each position with the longest k that matches beat any single k?
HG002 v1.1 against CHM13, chromosome hierarchy, HKS 0.4.0 commit 04bbc52, one index with s = 63.
Single k: 63, 47, 31, 21. Fallback: 63-31, 63-47-31, 63-47-31-21. Each scored before and after `hks smooth`.
A position is the start of a k-mer. "specific" = a chromosome label, "accuracy" = correct among specific,
"concordance" = correct among all, "adj_accuracy" leaves out acrocentric and X/Y swaps.

Checks:
- `ancestor_violations` must be 0: a shorter k-mer at the same start must match, with the same label or an ancestor.
- k = 31, 47 and 63 before smoothing must reproduce the heatmap data in the HKS repository (table below).
- tests/check_ladder.py compares labels and scores with brute force. It runs in the build job.

Predictions, before the run (percent of positions; "known" = from the earlier benchmark data):

| Run | Specific | Novel | Source |
|---|---|---|---|
| k31 | 81.1 | 3.0 | known |
| k47 | 86.7 | 4.8 | known |
| k63 | 88.4 | 6.5 | known |
| k31 smoothed | 97.6 (accuracy 99.2) | 0.0 | known, from the manuscript (older smoothing code) |
| k63-31 | 90.5, must lie in 88.4-91.9 | 3.0 | predicted |
| k63-31 smoothed | 97.9, accuracy at least that of k31 smoothed | 0 | predicted |

Not timed: no speed is to be quoted from these runs. They may run on any CPU node (`-C c`), without the excluded ones.
