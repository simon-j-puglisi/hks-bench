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

### Outcome, 2026-12-26 (job 3520079), percent of positions

| Run | Specific | Novel | Accuracy | Concordance | Concordance, smoothed |
|---|---|---|---|---|---|
| k21 | 72.0 | 1.9 | 99.83 | 71.9 | 96.4 |
| k31 | 81.1 | 3.0 | 99.81 | 81.0 | 96.8 |
| k47 | 86.7 | 4.8 | 99.78 | 86.5 | 97.3 |
| k63 | 88.4 | 6.5 | 99.76 | 88.2 | **97.6** |
| 63-31 | 90.9 | 3.0 | 99.67 | 90.6 | 97.0 |
| 63-47-31 | 91.1 | 3.0 | 99.62 | 90.8 | 96.9 |
| 63-47-31-21 | 91.8 | 1.9 | 99.55 | 91.4 | 96.5 |

- The checks passed: no ancestor violations, and k = 31, 47 and 63 reproduce the earlier benchmark data.
- Predictions: 63-31 specific 90.5, found 90.9; smoothed 97.9, found 97.8. Not foreseen: k = 63 alone beats every
  fallback after smoothing.
- Fallback labels are less reliable the shorter the match: 99.76% accurate at 63, 95.7 at 47, 94.6 at 31, 90.1 at 21
  (list 63-47-31-21).

## Labelling by the longest match, 2026-12-27 (tests/longest_match.cpp)
A list of k is not needed. The longest match starting at every position follows from one pass of matching statistics.
Starts whose longest match ends at the same place are suffixes of one s-mer, so their groups are nested, and one outward
sweep over the LCS array labels them all. The label can only move up the tree as k falls, so it lies between the label at
s and the label at the smallest k allowed. If those two agree, no sweep is needed. This takes two label arrays, whatever
the number of k values in between. It needs the LCS array itself, not only a suffix-group bitvector for one k.

- 54,748 positions in 300 random cases agree with brute force.
- Yeast (12 Mbp, two-level tree) and artificial satellite repeats, 0.1% and 1% differences: at 21-63 the two arrays agree for
  98.7-99.8% of s-mers, and the sweeps read at most 0.0012 LCS entries per query base. Human is not measured and will
  probably be harder.
- Longest match gives at most 0.1 points more specific labels than the list 63-47-31-21 there.

## Test of variable k with several label sets, planned 2026-12-27
Question: on one CHM13 index and one query genome (HG002), does the best k depend on what is being labelled? Label sets:
chromosome (already run), RepeatMasker class, CenSat satellite class. The last two follow KaryoScope, whose paper uses one
k for all its label sets and names this as a limit. Scored by class, before and after smoothing, for k = 21, 31, 47, 63.
Not included: a chimpanzee assembly and raw reads, considered first and dropped as less natural.

Labels given as intervals need care when k < s:
- HKS 0.4.0 cannot do it on a shared genome index. `--variable-k-support` stops at an assertion, because the pieces do not
  begin where indexed sequences begin. patches/hks-interval-labels.patch turns this into a skip.
- An s-mer must be labelled by its last base, as read, not its first. All s-mers of a k-mer group end at the same base of
  the k-mer but start s - k bases before it, so labelling by the first base would shift labels by up to s - k bases.
- The manuscript says that a k-mer gets the category of its starting position. That holds only for k = s. To be changed.
- src/pieces.rs cuts the genome accordingly. tests/check_intervals.py: 87,035 labels at k = 15 to 63, none wrong. Labels within
  s bases of a sequence end can differ.

Data (scripts/fetch_labelsets.sh): RepeatMasker of CHM13 v2.0 (April 2022, fragments), CenSat v2.1 of CHM13; RepeatMasker
of HG002 v1.1 (bigBed, aligned blocks only) and CenSat v2.0 of HG002 v1.1. Classes and priorities follow KaryoScope. Two
differences: its arm and noncentromeric labels are merged into "unannotated", and the trees are ours. The two CenSat
versions differ, as they did in KaryoScope.

Expected, written before the run:
- Repeats at k = 31 should come close to KaryoScope: about 85% exact before smoothing and 95% after it.
- Over all bases, k = 63 is probably best after smoothing for both sets. If one index needs several k, it should show in
  single classes: a shorter k for diverged or short repeats and for fast-changing satellites.
- What would settle it: a clear difference in the best k, after smoothing, between label sets or between large classes.

## Kraken2 with long k-mers, planned 2026-12-30 (scripts/kraken63.sh)
Kraken2 2.1.3 at k = 63 and 47, minimizer 31, no spaces, against HKS on HG002, before and after the same smoothing. Scored by
satellite class and separately for the acrocentric chromosomes. Test: tests/run_kraken63.sh, 800 values recomputed.

Expected, written before the run:
- Before smoothing the k = 63 numbers must match the original data: HKS 88.2% right, Kraken2 81.1%.
- After smoothing, Kraken2 at about 96.8-97.0% against 97.6% for HKS, so a gap below one point overall.
- The gap should be larger on acrocentric chromosomes and in satellites. If it is not, the main claim is weak.
