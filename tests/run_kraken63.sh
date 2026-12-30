#!/bin/bash
# Runs kraken63.sh on a small artificial genome and recomputes its comparison independently.
# usage: run_kraken63.sh HKS_BINARY KRAKEN_DIR
set -euo pipefail
R=$(cd "$(dirname "$0")/.." && pwd); T=$(mktemp -d); echo "test directory $T"; HK=$1
export HKSB_REPO=$R HKSB_DATA=$T/data HKSB_TOOLS=$T/tools HKSB_RUNS=$T/runs HKSB_KRAKEN_BIN=$2 SLURM_CPUS_PER_TASK=2; source "$R/scripts/env.sh"
F=$HKSB_RUNS/fallback; mkdir -p "$F/bed" "$CHROMS" "$ANNOT" "$(dirname "$HKS")" "$T/tmp"; cp "$HK" "$HKS"; rustc -O --edition 2021 -o "$LADDER" "$R/src/ladder.rs" 2> /dev/null
python3 - "$R" "$T" <<'P'
import random, sys
R, T = sys.argv[1:]; random.seed(8); D = T + '/data/'
rnd = lambda n: ''.join(random.choice('ACGT') for _ in range(n))
mut = lambda s, p: ''.join(random.choice('ACGT') if random.random() < p else c for c in s)
fam = [rnd(1500) for _ in range(6)]; order = [l.split() for l in open(R + '/data/order_all.tsv')]; q = {}; cen = []
for c, f in order:
    s = ''.join(rnd(random.randint(800, 2500)) + mut(random.choice(fam), .03) for _ in range(8))
    open(D + 'chromosomes/' + f, 'w').write('>%s\n' % c + ''.join(s[i:i + 60] + '\n' for i in range(0, len(s), 60)))
    for h in ('_MATERNAL', '_PATERNAL') if c != 'chrM' else ('',):
        z = mut(s, .012); z = z[:3000] + 'N' * 70 + z[3070:]; q[c + h] = z
        if c != 'chrM':
            for a, b, l in ((500, 2100, 'hor(x)'), (4000, 5000, 'ct'), (5000, 5031, 'HSat2')): cen.append('%s\t%d\t%d\t%s\t0\t.\t0\t0\t0\n' % (c + h, a, b, l))
names = sorted(q); random.shuffle(names)
open(D + 'hg002v1.1.fasta', 'w').write(''.join('>%s\n%s\n' % (n, q[n]) for n in names)); open(T + '/runs/fallback/contigs', 'w').write('\n'.join(names) + '\n')
open(D + 'annotation/hg002v1.1.cenSatv2.0.noheader.bed', 'w').write(''.join(cen))
open(T + '/files', 'w').write(''.join('%schromosomes/%s\n' % (D, f) for _, f in order)); open(T + '/names', 'w').write(''.join(c + '\n' for c, _ in order))
P
H=$R/data/chromosome_tree.txt
"$HKS" build-base -s 63 --input-file-list "$T/files" -o "$T/b.hksb" --external-memory "$T/tmp" 2> /dev/null
"$HKS" add-feature-set -i "$T/b.hksb" -o "$T/b.hksf" --feature-file-list "$T/files" --feature-names "$T/names" --feature-hierarchy "$H" --feature-set-name c --variable-k-support 2> /dev/null
for k in 63 47 31; do "$HKS" lookup -q "$HKSB_DATA/hg002v1.1.fasta" -i "$T/b.hksb" --feature-set-file "$T/b.hksf" -k $k --report-misses --no-header -o "$F/bed/k$k.bed" 2> /dev/null; "$HKS" smooth --feature-hierarchy "$H" -i "$F/bed/k$k.bed" -o "$F/bed/k$k.smooth.bed" --no-header 2> /dev/null; done
bash "$R/scripts/kraken63.sh" > "$T/log" 2>&1 || { tail -30 "$T/log"; exit 1; }; cut -c1-260 "$T/log"
python3 - "$R" "$T" <<'P'
import sys
R, T = sys.argv[1:]; F, D = T + '/runs/fallback/', T + '/runs/kraken63/'
tree = dict(l.split() for l in open(R + '/data/chromosome_tree.txt')); inner = set(tree.values()); names = open(F + 'contigs').read().split()
def load(p):
    v = [[] for _ in names]
    for l in open(p): q, a, b, x = l.split(); assert len(v[int(q)]) == int(a); v[int(q)] += [x] * (int(b) - int(a))
    return v
reg = {}
for l in open(D + 'regions.bed'): c, a, b, x = l.split(); reg.setdefault(c, []).extend([x] * (int(b) - int(a)))
tax = dict(l.split() for l in open(D + 'taxids.tsv')); n = 0
for k in (63, 47):
    raw = {}
    for l in open(D + 'kr%d.out' % k):
        w = l.rstrip().split('\t'); raw[w[1]] = [tax.get(t, 'none') for h in w[4].split() for t, m in [h.split(':')] for _ in range(int(m))]
    b = load(D + 'bed/kr%d.bed' % k); assert all(raw[x] == b[i] for i, x in enumerate(names)); print('conversion ok, k =', k)
    for s in ('', '.smooth'):
        A, B = load(F + 'bed/k%d%s.bed' % (k, s)), load(D + 'bed/kr%d%s.bed' % (k, s)); t = {}
        for i, x in enumerate(names):
            c = x.split('_')[0]; g = 'acrocentric' if c in ('chr13', 'chr14', 'chr15', 'chr21', 'chr22') else 'other_chromosomes'
            for p, (u, v) in enumerate(zip(A[i], B[i])):
                r = reg[x][p + (k - 1) // 2] if x in reg else 'other'
                cl = lambda l: 'none' if l == 'none' else 'right' if l == c else 'higher' if l in inner else 'wrong'
                for key in ('total', 'group:' + g, 'region:' + r, g + ':' + r):
                    z = t.setdefault(key, {}); z['n'] = z.get('n', 0) + 1
                    for f in ('A_' + cl(u), 'B_' + cl(v)): z[f] = z.get(f, 0) + 1
                    if (cl(u) == 'right') != (cl(v) == 'right'): f = 'only_A' if cl(u) == 'right' else 'only_B'; z[f] = z.get(f, 0) + 1
        got = {}
        for l in open(D + 'res/compare%d%s.tsv' % (k, s)):
            w = l.rstrip().split('\t')
            if len(w) > 5: got[w[1]] = dict(x.split('=') for x in w[2:])
        assert set(got) == set(t), set(got) ^ set(t)
        for key, z in t.items():
            assert int(got[key].pop('positions')) == z['n']
            for f, v in got[key].items(): assert abs(float(v) - 100. * z.get(f, 0) / z['n']) < 6e-4, (k, s, key, f); n += 1
print('KRAKEN63_OK: %d values recomputed' % n)
P
bash "$R/scripts/kraken63.sh" | tail -1
