# Microbial experiment: design, 2026-12-26 (draft, not run)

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
