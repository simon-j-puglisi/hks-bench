#!/usr/bin/env python3
"""prepare_micro.py SEL_DIR FNA_DIR OUT_DIR READS_PER_GROUP READ_LEN ERR SEED

Writes one upper-case FASTA per species (with Kraken2 taxon ids in the headers), a Kraken2 taxonomy,
and reads simulated from the held-out genomes, equal numbers per genome within a group."""
import collections, gzip, os, random, sys
sel, fna, out = sys.argv[1:4]; per_group, L, err, seed = int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7])
rnd = random.Random(seed)
def records(path):
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt') as f:
        s = []; seen = False
        for l in f:
            if l[0] == '>':
                if seen: yield ''.join(s).upper()
                s = []; seen = True
            else: s.append(l.strip())
        if seen: yield ''.join(s).upper()
tree = [l.split() for l in open(sel + '/tree.txt')]
ids = {'root': 1}
for c, p in tree: ids.setdefault(c, len(ids) + 1)
os.makedirs(out + '/fasta', exist_ok=True); os.makedirs(out + '/taxonomy', exist_ok=True)
ranks = {'d': 'superkingdom', 'p': 'phylum', 'c': 'class', 'o': 'order', 'f': 'family', 'g': 'genus', 's': 'species'}
with open(out + '/taxonomy/nodes.dmp', 'w') as f:
    f.write('1\t|\t1\t|\tno rank\t|\t-\t|\n')
    for c, p in tree: f.write('%d\t|\t%d\t|\t%s\t|\t-\t|\n' % (ids[c], ids[p], ranks[c[0]]))
with open(out + '/taxonomy/names.dmp', 'w') as f:
    for c, i in ids.items(): f.write('%d\t|\t%s\t|\t\t|\tscientific name\t|\n' % (i, c))
with open(out + '/taxids.tsv', 'w') as f: f.writelines('%d\t%s\n' % (i, c) for c, i in ids.items())
by = collections.defaultdict(list)
for l in open(sel + '/indexed.tsv'):
    s, x = l.rstrip('\n').split('\t'); by[s].append(x)
bases = n = 0; paths = []
for s in [l.strip() for l in open(sel + '/species.txt')]:
    p = '%s/fasta/%d.fna' % (out, ids[s]); paths.append(p)
    with open(p, 'w') as f:
        for x in by[s]:
            for r in records(os.path.join(fna, x)):
                n += 1; bases += len(r); f.write('>s%d|kraken:taxid|%d\n' % (n, ids[s]))
                for i in range(0, len(r), 100): f.write(r[i:i + 100] + '\n')
with open(out + '/files', 'w') as f: f.writelines(p + '\n' for p in paths)
print('indexed bases %d in %d sequences' % (bases, n))
held = collections.defaultdict(list)
for l in open(sel + '/heldout.tsv'):
    g, truth, s, x = l.rstrip('\n').split('\t'); held[g].append((truth, x))
rc = str.maketrans('ACGT', 'TGCA'); k = 0
with open(out + '/reads.fa', 'w') as fa, open(out + '/truth.tsv', 'w') as ft:
    for g in ('strain', 'species', 'genus'):
        made = 0
        for j, (truth, x) in enumerate(held[g]):
            want = per_group * (j + 1) // len(held[g]) - per_group * j // len(held[g])
            S = [r for r in records(os.path.join(fna, x)) if len(r) >= L]
            if not S: sys.exit('no contig of length %d in %s' % (L, x))
            W = [len(r) - L + 1 for r in S]; tries = 0; got = 0
            while got < want:
                tries += 1
                if tries > 100 * want + 1000: sys.exit('cannot sample reads from ' + x)
                r = rnd.choices(S, W)[0]; i = rnd.randrange(len(r) - L + 1); q = r[i:i + L]
                if q.strip('ACGT'): continue
                if rnd.random() < .5: q = q[::-1].translate(rc)
                if err: q = ''.join(rnd.choice('ACGT'.replace(c, '')) if rnd.random() < err else c for c in q)
                fa.write('>r%d\n%s\n' % (k, q)); ft.write('%s\t%s\t%s\n' % (g, truth, x)); k += 1; got += 1
            made += got
        print('reads from held-out %s: %d from %d genomes' % (g, made, len(held[g])))
