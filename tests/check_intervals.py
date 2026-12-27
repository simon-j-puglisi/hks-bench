#!/usr/bin/env python3
"""check_intervals.py HKS PIECES SCORE   Interval labels at several k from one index, against brute force.
A k-mer's label must be the LCA of the labels of its last base, as read, over all its occurrences on both strands."""
import os, random, subprocess, sys, tempfile
HKS, PIECES, SCORE = [os.path.abspath(x) for x in sys.argv[1:4]]
random.seed(5); d = tempfile.mkdtemp(); os.chdir(d); S = 63
tree = [('A', 'x'), ('B', 'x'), ('C', 'y'), ('D', 'y'), ('x', 'root'), ('y', 'root'), ('E', 'root')]
par = dict(tree); leaves = 'ABCDE'
def anc(v):
    r = [v]
    while v in par: v = par[v]; r.append(v)
    return r
def lca(a, b): return next(v for v in anc(b) if v in anc(a))
rc = lambda q: q[::-1].translate(str.maketrans('ACGT', 'TGCA'))
rnd = lambda n: ''.join(random.choice('ACGT') for _ in range(n))
def mut(s, p): return ''.join(random.choice('ACGT') if random.random() < p else c for c in s)
fam = {c: [rnd(random.randint(40, 300)) for _ in range(3)] for c in leaves}
shared = [rnd(120) for _ in range(3)]
def genome(p):
    g, parts = {}, {}
    for c in range(4):
        s, v = '', []
        for _ in range(60):
            l = random.choice(leaves); u = random.choice(shared) if random.random() < .15 else random.choice(fam[l])
            u = mut(u, p); u = rc(u) if random.random() < .5 else u; u = u[:random.randint(5, len(u))]
            if v and v[-1][2] == l: v[-1][1] += len(u)
            else: v.append([len(s), len(s) + len(u), l])
            s += u
        g['s%d' % c] = s; parts['s%d' % c] = v
    return g, parts
ref, pr = genome(.03); random.seed(6); qry, pq = genome(.05)
def fa(fn, g): open(fn, 'w').write(''.join('>%s\n%s\n' % x for x in g.items()))
def bed(fn, p): open(fn, 'w').write(''.join('%s\t%d\t%d\t%s\n' % (c, a, b, l) for c in p for a, b, l in p[c]))
fa('ref.fa', ref); fa('qry.fa', qry); bed('ref.bed', pr); bed('qry.bed', pq)
open('tree', 'w').write(''.join('%s %s\n' % x for x in tree)); open('names', 'w').write('\n'.join(leaves) + '\n')
open('qnames', 'w').write('\n'.join(qry) + '\n'); open('one', 'w').write(d + '/ref.fa\n')
def sh(*a, ok=True):
    r = subprocess.run(a, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if ok and r.returncode: sys.exit('FAILED %s\n%s' % (a[:3], r.stderr[-2000:]))
    return r.stdout
os.mkdir('tmp'); os.mkdir('pieces')
sh(HKS, 'build-base', '-s', str(S), '--input-file-list', 'one', '-o', 'b.hksb', '--external-memory', 'tmp')
sh(PIECES, 'ref.fa', 'ref.bed', 'names', str(S), 'pieces')
open('files', 'w').write(''.join('%s/pieces/%d.fna\n' % (d, i) for i in range(5)))
sh(HKS, 'add-feature-set', '-i', 'b.hksb', '-o', 'b.hksf', '--feature-file-list', 'files', '--feature-names', 'names',
   '--feature-hierarchy', 'tree', '--feature-set-name', 't', '--forward-only', '--variable-k-support')
def cat(p):
    r = {}
    for c in p:
        r[c] = [l for a, b, l in p[c] for _ in range(b - a)]
    return r
CR, CQ = cat(pr), cat(pq); checked = bad = edge = 0; kinds = {}
for k in (63, 47, 31, 21, 15):
    lab, near = {}, set()
    for c, s in ref.items():
        for i in range(len(s) - k + 1):
            y = s[i:i + k]
            if i < S or i + k > len(s) - S: near.add(y); near.add(rc(y))
            for z, l in ((y, CR[c][i + k - 1]), (rc(y), CR[c][i])): lab[z] = lca(lab[z], l) if z in lab else l
    out = {}
    for l in sh(HKS, 'lookup', '-q', 'qry.fa', '-i', 'b.hksb', '--feature-set-file', 'b.hksf', '-k', str(k), '--report-misses', '--no-header', '-o', 'k%d.bed' % k) or []: pass
    for l in open('k%d.bed' % k):
        q, a, b, v = l.split()
        for i in range(int(a), int(b)): out[int(q), i] = v
    n = dict(bases=0, exact=0, compatible=0, wrong=0, novel=0)
    for qi, (c, s) in enumerate(qry.items()):
        for i in range(len(s) - k + 1):
            y = s[i:i + k]; e = lab.get(y, 'none'); g = out[qi, i]; t = CQ[c][i + k - 1]
            n['bases'] += 1; n['novel' if g == 'none' else 'exact' if g == t else 'compatible' if g in anc(t) else 'wrong'] += 1
            if y in near: edge += g != e; continue
            checked += 1; bad += g != e; kinds[e] = kinds.get(e, 0) + 1
    r = sh(SCORE, 'tree', 'qnames', 'qry.bed', str(k), 'k%d.bed' % k, 'k%d' % k).split('\n')[0].split('\t')
    f = dict(x.split('=') for x in r[2:])
    ok = int(f['bases']) == n['bases'] and all(abs(float(f[z]) - 100. * n[z] / n['bases']) < 6e-4 for z in ('exact', 'compatible', 'wrong', 'novel'))
    bad += not ok
print('labels checked %d, wrong %d; near sequence ends, %d differ' % (checked, bad, edge)); print('expected labels seen:', kinds)
if bad or min(kinds.get(x, 0) for x in list('ABCDExy') + ['root', 'none']) == 0: sys.exit('CHECK FAILED in ' + d)
print('INTERVALS_OK')
