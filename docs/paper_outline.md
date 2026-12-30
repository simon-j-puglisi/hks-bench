# HKS methods paper: outline, second version, 2026-12-30

Replaces the version of 2026-12-27, which led with variable k. Nothing in Overleaf changes until this is agreed.
"Pending" marks results we do not have yet.

## The paper in brief
**Working title:** "Exact hierarchical annotation of genomes with long k-mers". The present title promises variable length.

**Main claim:** HKS gives every 63-mer of a human genome its exact lowest common ancestor label, from a 10.4 GiB index.
Long k-mers label human chromosomes better than 31-mers, and existing tools either cannot label them exactly or need far
more memory.

**Contributions, in order**
1. An index for exact hierarchical k-mer labels at human scale, for long k.
2. Several label sets on one index: chromosome, repeat class, satellite class and so on share about 7 GiB, and each set adds
   about 3 GiB.
3. k can be chosen after the index is built, for any k up to s, with a proof. Offered as a property of the index. We do not
   claim that one application needs several k.
4. An evaluation on human and on microbes, against Kraken2 and Cliffy.

Smoothing and the feature definitions stay as background, credited to KaryoScope.

## The evidence we already have
HG002 labelled by CHM13 chromosome, before smoothing. Percent of all positions.

| Tool | k | Right chromosome | Higher node | Not found | Index |
|---|---|---|---|---|---|
| HKS | 31 | 81.0 | 15.9 | 3.0 | 10.4 GiB |
| **HKS** | **63** | **88.2** | 5.1 | 6.5 | the same |
| Kraken2, minimizer 31 | 63 | 81.1 | 15.7 | 2.6 | 0.8 GiB |

**Kraken2 at k = 63 behaves like a 31-mer tool.** It labels the minimizer, which can be at most 31 bases, so most of the gain
from long k-mers is lost. The Kraken2 row comes from the heatmap data of the original benchmark. It also leaves 0.5% of
positions unlabelled because of N, which HKS counts as not found. Wrong chromosomes are rare for both: 0.21% for HKS at
k = 63, 0.16% for Kraken2.

## A smaller index
With k fixed at s, the space ideas of the RECOMB paper apply. Estimates for the human index with one label set, from the bits
per k-mer in that paper and 5 bits per label. Nothing has been built yet.

| Form | Structure + labels, bits | Total | Each further label set | Any k up to s |
|---|---|---|---|---|
| Now: both orientations, LCS array | 11 + 5 per s-mer | 10.4 GiB | 3.2 GiB | yes |
| Suffix-group bitvector instead of LCS | 6 + 5 per s-mer | 7.1 GiB | 3.2 GiB | no, one k |
| One orientation of each k-mer | 6.1 + 5 per canonical k-mer | 3.6 GiB | 1.6 GiB | no, one k |
| One orientation, compact rank (FBCS) | about 4 + 5 per canonical k-mer | 2.9 GiB | 1.6 GiB | no, one k |

- One orientation is not valid for k < s: a k-mer that ends one stored s-mer may start the reverse complement of another, where
  a suffix search cannot find it. That is why it was set aside while variable k was the headline.
- At k = s a k-mer and its reverse complement have the same label, so one label is enough. For labels given as intervals
  this needs the middle base of the k-mer (k odd) instead of the last one.
- Cost in time, from the paper: 1.3-2.1 times forward-skip on both orientations. FBCS costs 2.2-3.6 times more again.
- Labels become the largest part. They are the next thing to compress.
- Code: branch batched-search-one-orientation of sbwt-rs-cli (A. Diseth, last commit 2026-12-14, not merged on 2026-12-30).
- Proposal: the one-orientation form is the main index of the paper, and the present form is the option for any k up to s.

## The objection we must answer
Kraken2 at k = 63 has an index 13 times smaller (4 to 5 times against the one-orientation form) and was 1.6 times faster. Smoothing may close most of the gap: for HKS it
takes k = 31 to 96.8% and k = 63 to 97.6%, and Kraken2 has not been smoothed yet. If it ends near 97%, a reader can fairly
ask why exact labels are worth 10 GiB. Possible answers, none shown yet:
- places where smoothing cannot help: short events, breakpoints, acrocentric arms, satellites;
- label sets with short intervals, such as repeats, where a 1,000-base smoothing gap is coarse;
- speed, once the faster lookup is in.

This is the most important open question for the paper.

## Sections

### 1. Introduction
- Labelling every k-mer of a genome by category, with KaryoScope as the application.
- Long k-mers are more specific. Show the table above, or its main numbers, on the first page.
- The gap: Kraken2 labels minimizers of at most 31 bases. Cliffy is exact for matches of any length, but needs about 586 GiB
  to query a whole human genome (projected). Exact coloured de Bruijn graphs store sets of labels, not a hierarchy.

### 2. Preliminaries
- SBWT, LCS array and matching statistics, as now.
- Hierarchy and labels in half a page, credited.

### 3. The HKS index
- 3.1 Structure and construction. Update the LCA text, as the code now handles large trees.
- 3.2 Queries at k = s.
- 3.3 Several label sets on one index, including labels given as intervals.
- 3.4 Choosing k after indexing: the lemma with its proof, priming, and the theorem. One section. For interval labels, a
  k-mer takes the label of its last base; the draft's rule (starting position) is only right for k = s.
- 3.5 Faster lookup: batching, prefetching, one-line rank, skipping. Pending the sbwt crate.
- 3.6 Comparison with full-text indexes, shortened. Smoothing in one paragraph.

Longest-match labelling (the former fallback) goes to the discussion in two sentences. It did not help after smoothing.

### 4. Results
- 4.1 **Long k-mers label human chromosomes better.** HG002 and NA19185, k = 21 to 63, before and after smoothing. HG002
  done for HKS; NA19185 at k = 63 pending.
- 4.2 **Against Kraken2 at the same k.** Labels before and after smoothing, by chromosome and by region. Smoothed Kraken2
  pending.
- 4.3 **Cost.** Build time and memory, index size, query speed and memory, thread scaling, with uncompressed input. HKS and
  Kraken2 on the whole genome, Cliffy on the five acrocentric chromosomes. Pending.
- 4.4 **Several label sets on one index.** Chromosome, repeat and satellite labels, with the cost of each added set. Pending,
  scripts ready.
- 4.5 **Microbes.** Short: the method carries over, and there a short k is best (k = 21 in the pilot). This is where choosing
  k after indexing is useful in practice.
- 4.6 **Example.** The RPE1 X;10 translocation.

### 5. Discussion
- Limits: k at most s, 146 GiB to build in memory (16 GiB on disk, more slowly), one label per k-mer and set.

### Supplement
SBWT example, theorem proof, smoothing algorithm, repeat hierarchy, chromosome error analysis, excluded contigs, all Kraken2
settings, heatmaps, node shares for k = 1 to 63.

## Main figures and tables
| Item | Content | State |
|---|---|---|
| Fig. 1 | The index and a query on a toy example, with two label sets | to draw |
| Fig. 2 | Right, higher and not-found shares against k, HKS and Kraken2 | HKS done, Kraken2 at k = 47 needed |
| Fig. 3 | Where exact labels matter after smoothing | pending, decides the paper |
| Fig. 4 | RPE1 translocation | exists in the supplement |
| Table 1 | Tools compared, with Cliffy added | to revise |
| Table 2 | Cost | rerun |

## Work needed, in order
1. Smooth Kraken2's k = 63 output and compare it with HKS, overall and by region. Scripts ready (scripts/kraken63.sh);
   decides how strong the main claim is.
2. The label-set run. Scripts ready (commit efe9213), nothing submitted yet.
3. NA19185 at k = 63.
4. One-orientation index and batched lookup in HKS, once the sbwt branch is merged. Then all timings.

## What the results could change
- **Smoothed Kraken2 is clearly worse, or worse in regions that matter:** the outline stands.
- **Smoothed Kraken2 is as good everywhere:** lead with several label sets and speed, and say plainly that exactness matters
  mainly without smoothing.
- **The faster lookup beats Kraken2:** the objection above loses much of its force.

## Decisions
- 2026-12-27: smoothing is credited to KaryoScope and is not a contribution.
- 2026-12-27: fallback may become a query mode in HKS, developed privately, away from the public repository, and merged later.
- 2026-12-27: NA19185 stays.
- 2026-12-27: the definitions in the present Section 3 are credited background, not a contribution. What HKS adds is the
  exact label for every k up to s from one index.
- 2026-12-30: variable k is no longer the headline.
- Open: one-orientation index as the main form.
- Open: use of a 3 TB node for Cliffy on the whole human genome.
