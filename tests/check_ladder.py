#!/usr/bin/env python3
"""check_ladder.py HKS LADDER   Compares lookup + ladder with brute force on small random genomes."""
import os, random, subprocess, sys, tempfile
HKS, LAD = sys.argv[1:3]
random.seed(11)
d = tempfile.mkdtemp(); os.chdir(d)
tree = [l.split() for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../data/chromosome_tree.txt'))]
par = dict(tree); leaves = [c for c, _ in tree if c not in set(par.values())]
def anc(x):
    r = [x]
    while x in par: x = par[x]; r.append(x)
    return r
def lca(a, b):
    A = anc(a); return next(x for x in anc(b) if x in A)
rc = lambda q: q[::-1].translate(str.maketrans('ACGT', 'TGCA'))
rnd = lambda n: ''.join(random.choice('ACGT') for _ in range(n))
def mut(s, p): return ''.join(random.choice('ACGT') if random.random() < p else c for c in s)
shared = [rnd(300) for _ in range(6)]
ref = {c: rnd(500) + mut(random.choice(shared), .02) + rnd(300) + mut(random.choice(shared), .02) for c in leaves}
for i, c in enumerate(leaves): open('%d.fna' % i, 'w').write('>%s\n%s\n' % (c, ref[c]))
open('files', 'w').write(''.join('%s/%d.fna\n' % (d, i) for i in range(len(leaves))))
open('names', 'w').write('\n'.join(leaves) + '\n')
open('tree', 'w').write(''.join('%s %s\n' % tuple(x) for x in tree))
qs = []
for c in leaves + ['other']:
    s = mut(ref.get(c, rnd(900)), .012)
    if c == 'chr5': s = s[:400] + 'N' * 80 + s[400:]
    if c == 'chrX': s = s[:500] + mut(ref['chrY'][300:900], .01) + s[500:]
    if c == 'chr13': s = s[:300] + ref['chr21'][100:500] + s[300:]
    qs.append((c + '_MATERNAL' if c != 'other' else 'contig_1', s))
open('q.fa', 'w').write(''.join('>%s\n%s\n' % x for x in qs)); open('contigs', 'w').write(''.join('%s\n' % x[0] for x in qs))
def sh(*a):
    r = subprocess.run(a, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if r.returncode: sys.exit('FAILED %s\n%s' % (a[:3], r.stderr[-2000:]))
    return r.stdout
os.mkdir('tmp')
sh(HKS, 'build-base', '-s', '63', '--input-file-list', 'files', '-o', 'b.hksb', '--external-memory', 'tmp')
sh(HKS, 'add-feature-set', '-i', 'b.hksb', '-o', 'b.hksf', '--feature-file-list', 'files', '--feature-names', 'names',
   '--feature-hierarchy', 'tree', '--feature-set-name', 'c', '--variable-k-support')
KS = (63, 47, 31, 21); lab = {}
for k in KS:
    m = {}
    for c in leaves:
        for z in (ref[c], rc(ref[c])):
            for i in range(len(z) - k + 1):
                w = z[i:i + k]; m[w] = lca(m[w], c) if w in m else c
    lab[k] = m
    sh(HKS, 'lookup', '-q', 'q.fa', '-i', 'b.hksb', '--feature-set-file', 'b.hksf', '-k', str(k), '--report-misses', '--no-header', '-o', 'k%d.bed' % k)
ac = {'chr13', 'chr14', 'chr15', 'chr21', 'chr22'}; bad = 0; checked = 0
for lad in ((63,), (47,), (31,), (21,), (63, 31), (63, 47, 31), (63, 47, 31, 21)):
    exp = []; n = dict(positions=0, leaf=0, multi=0, novel=0, right=0, acro_swap=0, sex_swap=0); tier = dict.fromkeys(lad, 0)
    for qi, (name, s) in enumerate(qs):
        for i in range(len(s) - min(lad) + 1):
            hit = next(((k, lab[k][s[i:i + k]]) for k in lad if i + k <= len(s) and s[i:i + k] in lab[k]), None)
            l = hit[1] if hit else 'none'; exp.append((qi, i, l))
            if name == 'contig_1': continue
            t = name.split('_')[0]; n['positions'] += 1
            if hit: tier[hit[0]] += 1
            if not hit: n['novel'] += 1
            elif l not in leaves: n['multi'] += 1
            else:
                n['leaf'] += 1
                if l == t: n['right'] += 1
                elif l in ac and t in ac: n['acro_swap'] += 1
                elif l in ('chrX', 'chrY') and t in ('chrX', 'chrY'): n['sex_swap'] += 1
    out = sh(LAD, 'tree', 'contigs', 'o.bed', 'x', *['%d:k%d.bed' % (k, k) for k in lad])
    got = [(int(q), i, l) for q, a, b, l in (x.split('\t') for x in open('o.bed').read().splitlines()) for i in range(int(a), int(b))]
    checked += len(exp); bad += got != exp
    rows = [x.split('\t') for x in out.splitlines()]
    v = dict(x.split('=') for x in next(r for r in rows if r[1] == 'total')[2:])
    p = lambda a, b: '%.3f' % (100.0 * a / b)
    want = dict(positions=str(n['positions']), specific=p(n['leaf'], n['positions']), multigroup=p(n['multi'], n['positions']),
                novel=p(n['novel'], n['positions']), accuracy='%.4f' % (100.0 * n['right'] / n['leaf']), concordance=p(n['right'], n['positions']),
                adj_accuracy='%.4f' % (100.0 * n['right'] / (n['leaf'] - n['acro_swap'] - n['sex_swap'])),
                wrong=str(n['leaf'] - n['right']), acro_swap=str(n['acro_swap']), sex_swap=str(n['sex_swap']))
    diff = {k: (v[k], want[k]) for k in want if v[k] != want[k]}
    if diff: bad += 1; print('ladder', lad, 'differs', diff)
    if ['x', 'ancestor_violations', '0'] not in rows: bad += 1; print('ladder', lad, 'ancestor violations')
    if ['x', 'excluded_contig', 'contig_1'] not in rows: bad += 1; print('excluded contig not reported')
    if len(lad) > 1:
        for k in lad:
            if ['x', 'share_from_k%d' % k, p(tier[k], n['positions'])] not in rows: bad += 1; print('tier share', lad, k)
    if n['acro_swap'] == 0 or n['sex_swap'] == 0 or n['multi'] == 0: bad += 1; print('test data too easy', lad, n)
print('check_ladder: %d positions compared, %d problems' % (checked, bad)); sys.exit(1 if bad else 0)
