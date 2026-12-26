#!/usr/bin/env python3
"""check_rule.py RUN_DIR   Recomputes every score in res/ from the label files with an independent implementation."""
import collections, math, os, sys
os.chdir(sys.argv[1]); LEN = 150
par = dict(l.split() for l in open('sel/tree.txt')); ids = dict(l.rstrip('\n').split('\t') for l in open('taxids.tsv'))
def up(x):
    r = [x]
    while x in par: x = par[x]; r.append(x)
    return r
A = {x: up(x) for x in list(par) + ['root']}
def lca(a, b): s = set(A[a]); return next(x for x in A[b] if x in s)
truth = [l.split('\t')[:2] for l in open('truth.tsv')]
def bed(k):
    v = [[None] * (LEN - k + 1) for _ in truth]
    for l in open('k%d.bed' % k):
        q, s, e, x = l.rstrip('\n').split('\t')
        if x != 'none': v[int(q)][int(s):int(e)] = [x] * (int(e) - int(s))
    return v
B = {k: bed(k) for k in (63, 31, 21)}
def ladder(ks): return [[next((B[k][q][i] for k in ks if i < LEN - k + 1 and B[k][q][i]), None) for i in range(LEN - min(ks) + 1)] for q in range(len(truth))]
def kraken(f):
    V, own = [], []
    for l in open(f):
        w = l.rstrip('\n').split('\t'); v = []
        for t in w[4].split(): a, n = t.split(':'); v += [None if a in '0A' else ids[a]] * int(n)
        V.append(v); own.append(ids[w[2]] if w[0] == 'C' else None)
    return V, own
def call(v, c):
    h = collections.Counter(x for x in v if x)
    if not h: return {None}
    sc = {x: sum(n for y, n in h.items() if y in A[x]) for x in h}; m = max(sc.values()); top = [x for x in h if sc[x] == m]
    b = top[0]
    for x in top[1:]: b = lca(b, x)
    while b and sum(n for y, n in h.items() if b in A[y]) < math.ceil(c * len(v) - 1e-9): b = par.get(b)
    return b
def cat(x, t): return 'none' if x is None else 'exact' if x == t else 'above' if x in A[t] else 'below' if t in A[x] else 'wrong'
bad = n = 0
def check(name, V):
    global bad, n
    got = {}
    for l in open('res/%s.tsv' % name):
        w = l.rstrip('\n').split('\t')
        if w[1].startswith('share='): got[(w[1][6:], w[2])] = dict((a, int(b)) for a, b in (x.split('=') for x in w[3:]))
    for c in ('0.00', '0.10', '0.35', '0.50', '1.00'):
        want = collections.defaultdict(collections.Counter)
        for v, (g, t) in zip(V, truth): 
            x = call(v, float(c)); x = None if x == {None} else x; want[g][cat(x, t)] += 1
        for g in want:
            for k in ('exact', 'above', 'below', 'wrong', 'none'):
                n += 1
                if got[(c, g)][k] != want[g][k]: bad += 1; print(name, c, g, k, got[(c, g)][k], want[g][k])
for name, ks in (('hks63', (63,)), ('hks31', (31,)), ('hks21', (21,)), ('hks63-31', (63, 31)), ('hks63-31-21', (63, 31, 21)), ('hks31-21', (31, 21))): check(name, ladder(ks))
for name in ('kraken_default', 'kraken_exact'):
    V, own = kraken(name + '.out'); check(name, V)
# HKS labels at k = 31 against the exact LCA from the indexed sequences
K = 31; rc = lambda s: s[::-1].translate(str.maketrans('ACGT', 'TGCA')); lab = {}
for f in open('files'):
    s = ids[os.path.basename(f.strip())[:-4]]; seqs = []; 
    for l in open(f.strip()):
        if l[0] == '>': seqs.append([])
        else: seqs[-1].append(l.strip())
    for x in map(''.join, seqs):
        for z in (x, rc(x)):
            for i in range(len(z) - K + 1):
                w = z[i:i + K]
                if 'N' not in w: lab[w] = lca(lab[w], s) if w in lab else s
R = [l.strip() for l in open('reads.fa') if l[0] != '>']; kb = kraken('kraken_exact.out')[0]; hb = kbad = 0; tot = 0
for q, r in enumerate(R):
    for i in range(LEN - K + 1):
        t = lab.get(r[i:i + K]); tot += 1; hb += B[31][q][i] != t; kbad += kb[q][i] != t
print('check_rule: %d scores compared, %d differ | k=31 labels: %d checked, HKS wrong %d, Kraken2 (exact setting) wrong %d' % (n, bad, tot, hb, kbad))
sys.exit(1 if bad or hb else 0)
