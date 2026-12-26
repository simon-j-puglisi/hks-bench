#!/usr/bin/env python3
"""test_micro.py REPO WORK   Fake HumGut with related genomes; run after setting HKSB_* paths (see run_micro.sh)."""
import gzip, os, random, sys
random.seed(8); d = sys.argv[1]; os.makedirs(d + '/fna', exist_ok=True)
rnd = lambda n: ''.join(random.choice('ACGT') for _ in range(n))
mut = lambda s, p: ''.join(random.choice('ACGT') if random.random() < p else c for c in s)
cols = 'HumGut_name cluster975 cluster95 gtdb_tax_id gtdb_name gtdb_taxonomy prevalence_score metagenomes_present completeness contamination GC genome_size source genome_type cluster975_size cluster95_size genome_file'.split()
rows = []; n = 0
for f in range(6):
    F = rnd(6000)
    for g in range(random.choice((1, 3, 4))):
        G = mut(F, .15)
        for s in range(random.choice((1, 3, 4))):
            S = mut(G, .08)
            for _ in range(random.choice((1, 2, 4, 8))):
                n += 1; x = mut(S, .03); q = random.random()
                c, k, src = ('NA', 'NA', 'RefSeq') if q < .4 else ('95.5', '1.2', 'UHGG') if q < .9 else ('60', '9', 'UHGG')
                name = 'G%d.fna.gz' % n
                if random.random() > .03:
                    with gzip.open('%s/fna/%s' % (d, name), 'wt') as o: o.write('>a x\n%s\n>b\n%sNNNN%s\n' % (x[:2000].lower(), x[2000:4000], x[4000:]))
                t = 'd__B;p__P;c__C;o__O;f__F%d;g__G%d_%d;%s' % (f, f, g, 's__' if n % 40 == 0 else 's__G%d_%d sp%d' % (f, g, s))
                rows.append(['H', str(n), '1', '1', 'x', t, '0', '1', c, k, '0.4', '6000', src, 'MAG', '1', '1', name])
open(d + '/HumGut2.tsv', 'w').write('\n'.join('\t'.join(r) for r in [cols] + rows) + '\n')
