# Microbial experiment: design, 2026-12-26 (scripts ready, not run)

Data: HumGut2 (31,225 genomes; table has GTDB taxonomy, completeness, contamination and cluster per genome).

Question 1: how often does each tool give the exact LCA label of a k-mer?
Question 2: with one shared read rule, how accurate are reads at species, genus and family level, and does
choosing k per position help?

## Genomes
- Keep completeness >= 90 and contamination <= 5, with a named species.
- Leaves of the tree are species. Inner nodes are genus, family, order, class, phylum, domain.
- Held out, never indexed: (a) new strain: other genomes of an indexed species; (b) new species: whole species
  whose genus stays indexed; (c) new genus: whole genera whose family stays indexed.
- The right answer for a read is the lowest indexed rank of its genome: species, genus or family.
- HumGut appears to keep one genome per 97.5% identity cluster, so held-out strains should be well diverged.
  At 96.5% identity a k-mer survives with probability 0.47 (k = 21), 0.33 (31), 0.11 (63), if differences are
  spread evenly.

## Reads
150 bp, 0.5% substitution errors, equal numbers from (a), (b) and (c). Long reads later, if useful.

## Tools
- HKS: k = 63, 31, 21, and fallback 63-31-21, from one index.
- Kraken2: defaults, and k = 31 with minimizer length 31 and no spaced seed.
- Cliffy: one document per species, in tree order, as large a subset as fits.
- The same read rule for HKS and Kraken2, applied to the per-k-mer labels that both print: choose the leaf-to-root
  path with the most k-mers, then move up until a given share of the read's k-mers agrees. Report the whole curve
  over that share, not one setting. Kraken2's own calls are reported too. Cliffy's own calls separately.

## Order
1. Pilot of about 1,000 genomes: correctness, memory per genome, first accuracy numbers.
2. Full set if the pilot's memory allows.
3. Timing only after the new sbwt crate is in HKS, with plain FASTA for every tool.

## Fixed after looking at the table, 2026-12-26
- Quality is missing for all 2,962 RefSeq genomes and only for them. They are kept. Pool: 8,754 genomes, 22.7 Gbp,
  3,288 species, 720 genera, 156 families. Every genome is its own 97.5% cluster.
- Pilot: whole families in random order until about 1,000 genomes are indexed, at most 5 per species, 100,000
  reads per held-out group. Full: all families, at most 20 per species.
- Kraken2 2.1.3 is built without low-complexity masking, because HKS does not mask.
- "default" is k = 35, minimizer 31, 7 spaces. "exact" is k = 31, minimizer 31, no spaces, no minimum hit groups.

## Checks (tests/run_micro.sh, fake related genomes)
- 600 scores equal those of an independent implementation. 540,000 HKS labels at k = 31 equal brute force.
- Our rule on Kraken2's own k-mer labels gives Kraken2's own calls, with none differing in the exact setting.

## Expectations, before the run
- Labels: Kraken2 in the exact setting should agree with HKS on nearly all 31-mers. On small data it agreed on all.
  Exactness alone will not be a visible advantage there; the default setting is the more relevant comparison.
- Reads: with this rule, fallback should score almost the same as its shortest k alone. A longer k only refines
  labels the shorter one already gives. In the fake data 63-31 equalled 31, and 63-31-21 nearly equalled 21.
- k = 21 should be the most sensitive for all three groups and also give the most over-specific calls for new
  species and genera. Kraken2's default should fall between k = 31 and k = 21.
- So the case to make on microbes is choosing k after indexing, from one index, not fallback as such, unless the
  real data say otherwise.

## Pilot outcome, 2026-12-26 (job 3521407)
1,067 genomes, 765 species, 12 families. Reads called with the shared rule at share 0.10, percent of 100,000 reads.
"Exact" = the lowest right rank. "Wrong" = off the right path.

| Tool | New strain: exact / wrong | New species: exact / wrong | New genus: exact / wrong |
|---|---|---|---|
| HKS k = 63 | 25.5 / 13.1 | 2.4 / 3.1 | 0.3 / 1.3 |
| HKS k = 31 | 32.5 / 12.8 | 5.0 / 4.4 | 1.1 / 1.9 |
| HKS k = 21 | 32.4 / 10.7 | 7.3 / 5.1 | 5.1 / 2.6 |
| HKS 63-31-21 | 35.3 / 17.5 | 5.8 / 6.0 | 4.7 / 2.7 |
| Kraken2 default | 32.3 / 11.2 | 6.3 / 4.6 | 2.6 / 2.0 |

- As expected, k = 21 is the most sensitive and Kraken2's default falls between k = 31 and k = 21 on new species and genera.
- Fallback gives more exact calls on new strains but clearly more wrong ones.
- The new-genus group holds only 4 genomes, so its numbers are weak evidence.
- Exact Kraken2 and HKS agree on 36.0 M 31-mers. They differ on 27: Kraken2 reports 23 that HKS says are absent, and is less
  specific on 4.
- Size: HKS 9.5 GB, Kraken2 default 2.7 GB, Kraken2 exact 8.7 GB.
