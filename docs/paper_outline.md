# HKS methods paper: outline for approval, 2026-12-27

Nothing in Overleaf changes until this is agreed. "Pending" marks results we do not have yet.

## The paper in brief
**Title:** keep "Hierarchical genomic feature annotation with variable-length queries".

**Main claim:** one index built for length s gives, for any k up to s chosen afterwards, the exact lowest common ancestor
label of every k-mer in a query, at human-genome scale (s = 63: 10.4 GiB).

**Contributions, in order**
1. An index for exact hierarchical labels at every k up to s, with a proof.
2. Priming: a linear scan turns the labels for s into the labels for k.
3. Fallback queries: the user gives a few values of k, for example 63, 47, 31 and 21. Each position gets the label of the
   longest of these whose k-mer, starting there, occurs in the index.
4. An evaluation on human chromosomes and on microbes, against Kraken2 and Cliffy.

Smoothing becomes post-processing, credited to KaryoScope. The definitions of category, hierarchy, feature and feature set
(present Section 3) stay as background, also credited.

## Sections

### 1. Introduction
- Problem: k is fixed at indexing time. Short k-mers are shared, long ones are lost to variation.
- Show the trade-off early with our own numbers: on HG002, going from k = 31 to 63 raises chromosome-specific k-mers from
  81.1% to 88.4%, but also unmatched ones from 3.0% to 6.5%.
- State the gap carefully. Cliffy already gives exact labels for matches of any length. HKS differs in labelling every
  k-mer, with one array access each after priming, from an index whose size follows the number of distinct s-mers.
- KaryoScope as the application that motivates this. Move the RPE1 example to Results.

### 2. Preliminaries
- Mostly as now: SBWT, LCS array, matching statistics.
- Category hierarchy and labels, shortened from the present Section 3 to about half a page.

### 3. The HKS index
- 3.1 Structure and construction. Mostly as now. Replace the LCA table text, as the code now handles large trees.
- 3.2 Priming, with the lemma **and its proof in the main text**, and a small worked figure (new).
- 3.3 Queries, with the theorem. Its proof can stay in the supplement.
- 3.4 Fallback queries (new). A shorter k-mer at the same start has the same label or an ancestor of it, so falling back
  can lose detail but never contradict. One pass of matching statistics serves the whole list of k, with one primed label
  array per k (about 3.3 GiB each for human).
- 3.5 Faster lookup (new, pending the sbwt crate): batching, prefetching, one-line rank, skipping. Cite the RECOMB paper.
- 3.6 Comparison with full-text indexes. As now, shortened.
- 3.7 Smoothing. One paragraph, with the pseudocode in the supplement.

### 4. Results
- 4.1 **What k does to labels.** Promote two supplementary figures: share of k-mers at each node of the tree for k = 1-63,
  and leaf share against matched share for k = 16-255. All from one index, except k above 63.
- 4.2 **Fallback on HG002 and NA19185.** Single k against fallback, before and after smoothing. HG002 pending from the
  current run; NA19185 not run.
- 4.3 **Human benchmark.** HKS, Kraken2 and Cliffy: build time and memory, index size, query speed, query memory, thread
  scaling. Everything rerun with uncompressed input. Pending.
- 4.4 **Microbes.** HumGut genomes with held-out strains, species and genera; same read rule for every tool. Main message:
  k can be tuned after indexing. Pending.
- 4.5 **Example.** The RPE1 X;10 translocation as a figure.
- Concordance after smoothing becomes a short part of 4.2. The error analysis goes to the supplement.

### 5. Discussion
- Limits: queries are bounded by s, building in memory took 146 GiB, one label rather than a set of categories.
- Choosing k separately at each position. Smaller LCS replacement, if we do not implement it.

### Supplement
SBWT example, theorem proof, smoothing algorithm, repeat hierarchy, chromosome error analysis, excluded contigs, all
Kraken2 settings, comparison heatmaps.

## Main figures and tables
| Item | Content | State |
|---|---|---|
| Fig. 1 | One index, several k: priming and fallback on a toy example | to draw |
| Fig. 2 | Labels against k | exists in the supplement |
| Fig. 3 | Fallback against single k | pending |
| Fig. 4 | Microbial read accuracy | pending |
| Fig. 5 | RPE1 translocation | exists in the supplement |
| Table 1 | Tools compared, with Cliffy added | to revise |
| Table 2 | Human benchmark | rerun |

## What the results could change
- **Fallback gives little gain:** drop contribution 3 to a remark and lead Results with 4.1.
- **Cliffy on the whole genome:** counted on 2026-12-26. It needs about 586 GiB to query (projected), too much for our
  503 GiB nodes. Compare all three tools on the five acrocentric chromosomes (about 72 GiB), and report the projection for
  the whole genome, unless a larger node is available.
- **Kraken2 is much faster on uncompressed input:** report it plainly; the case rests on exactness and free choice of k.
- **Microbial results show no benefit from tuning k:** keep 4.4 short, as evidence that the method carries over.

## Work needed beyond writing
- Fallback is so far computed outside HKS by combining separate runs. To present it as a method it should be a query mode
  in HKS, tested against those runs.
- Fallback run for NA19185.
- Batched lookup, once the crate is ready. Then all timings.

## Proposed after the first results, 2026-12-27 (not agreed yet)
- Fallback becomes a short subsection, not a contribution. After smoothing, k = 63 alone is better (97.6% concordance) than
  any fallback (at most 97.0%).
- If it stays, define it as the longest match starting at each position, down to a smallest k. No list of k is needed, and
  two label arrays suffice (docs/notes.md).
- The effect of k becomes the main human result: k = 63 instead of the draft's 31 raises concordance from 81.0% to 88.2%
  before smoothing and from 96.8% to 97.6% after it. On microbes the best k is much shorter.
- Weakness: the human and microbial results come from different indexes, so they show that k must suit the data, not that one
  index needs several k. Two fixed-k indexes would do as well once the right k is known. Within each index, one k was best
  for essentially all queries so far. Before smoothing, fallback is the only result that needs several k from one index.
- Proposed test: one CHM13 index, queries of growing distance (HG002 assembly, a chimpanzee assembly, noisy long reads of
  HG002). Does the best k fall as distance grows, before and after smoothing?

## Decisions
- 2026-12-27: smoothing is credited to KaryoScope and is not a contribution.
- 2026-12-27: fallback may become a query mode in HKS, developed privately, away from the public repository, and merged later.
- 2026-12-27: NA19185 stays.
- 2026-12-27: the definitions in the present Section 3 are credited background, not a contribution. What HKS adds is the
  exact label for every k up to s from one index.
- Open: use of a 3 TB node for Cliffy on the whole human genome.
