#!/bin/bash
# Runs fetch, build and experiment for the label sets on a small artificial genome, with stand-ins for Slurm and the
# download site. usage: run_labelsets.sh HKS_SOURCE_DIR HKS_BINARY   Needs cargo and the Python package pybigtools.
set -euo pipefail
R=$(cd "$(dirname "$0")/.." && pwd); SRC=$1; HK=$2; T=$(mktemp -d); echo "test directory $T"
mkdir -p "$T/bin" "$T/home/proj/hks-bench-data" "$T/home/proj/hks-bench-tools" "$T/home/proj/hks-bench-runs/fallback" "$T/s3"
cat > "$T/bin/sbatch" <<'S'
#!/bin/bash
echo "sbatch $*" >> "$STUB/calls"; o=
while [ $# -gt 0 ]; do case "$1" in -o) o=$2; shift 2;; -J|-t) shift 2;; --*) shift;; *) break;; esac; done
bash "$1" > "$o" 2>&1 || { echo "job failed: $o" >&2; tail -20 "$o" >&2; exit 1; }
echo $((RANDOM+1000))
S
chmod +x "$T/bin/sbatch"
export CARGO_HOME=${CARGO_HOME:-$HOME/.cargo} RUSTUP_HOME=${RUSTUP_HOME:-$HOME/.rustup}
export HOME=$T/home PATH=$T/bin:$PATH STUB=$T HKSB_S3=file://$T/s3 HKSB_ANYSIZE=1 SLURM_CPUS_PER_TASK=4
HKSB_REPO=$R; source "$R/scripts/env.sh"
mkdir -p "$HKS_DIR"; tar -C "$SRC" --exclude=./target -cf - . | tar -C "$HKS_DIR" -xf -; touch "$HKS_DIR/fetch.ok"
python3 - "$T" <<'P'
import gzip, os, random, sys, pybigtools
random.seed(4); T = sys.argv[1]; D = T + '/home/proj/hks-bench-data/'
rnd = lambda n: ''.join(random.choice('ACGT') for _ in range(n))
mut = lambda s, p: ''.join(random.choice('ACGT') if random.random() < p else c for c in s)
fam = {'LINE': rnd(900), 'SINE': rnd(300), 'LTR': rnd(500), 'DNA': rnd(200), 'Satellite': rnd(171), 'Simple_repeat': 'TTAGG' * 12}
sat = {'hor': rnd(700), 'HSat2': rnd(400), 'ct': rnd(900)}
def make(seqs, base, p):
    g, rep, cen = {}, [], []
    for c in seqs:
        s = ''; random.seed(base[c[:4]])
        plan = [(random.choice(list(fam)), random.randint(60, 400), random.random()) for _ in range(150)]; u = [rnd(n) for _, n, _ in plan]
        random.seed(hash(p) % 999 + len(c))
        for i, ((f, n, z), x) in enumerate(zip(plan, u)):
            s += mut(x, p); q = mut(fam[f], .05 + p); q = q[:max(40, int(z * len(q)))]
            rep.append((c, len(s), len(s) + len(q), f)); s += q
            if i % 25 == 24:
                for k, v in sat.items(): v = mut(v, .02 + p); cen.append((c, len(s), len(s) + len(v), k)); s += v
        g[c] = s
    return g, rep, cen
base = {'chr1': 1, 'chr2': 2, 'chrM': 3}
ref, rr, rc = make(['chr1', 'chr2', 'chrM'], base, 0.0)
qry, qr, qc = make(['chr1_MATERNAL', 'chr2_MATERNAL', 'chr1_PATERNAL', 'chr2_PATERNAL', 'chrM'], base, .01)
x = 'chr1_PATERNAL'; qry[x] = qry[x][:5000] + 'N' * 100 + qry[x][5100:]
with gzip.open(D + 'chm13v2.0.fa.gz', 'wt') as f: f.write(''.join('>%s\n%s\n' % z for z in ref.items()))
open(D + 'hg002v1.1.fasta', 'w').write(''.join('>%s\n%s\n' % z for z in qry.items()))
open(T + '/ref.fa', 'w').write(''.join('>%s\n%s\n' % z for z in ref.items()))
open(T + '/home/proj/hks-bench-runs/fallback/contigs', 'w').write(''.join('%s\n' % z for z in qry))
C, H = [T + '/s3/' + z + '/assemblies/annotation/' for z in ('CHM13', 'HG002')]
for z in (C, H + 'repeatmasker', H + 'centromere/hg002v1.1_v2.0'): os.makedirs(z)
open(C + 'chm13v2.0_RepeatMasker_4.1.2p1.2022Apr14.bed', 'w').write(''.join('%s\t%d\t%d\tnm\t9\t+\t%s\tfm\t1.0\t7\n' % (c, a, b, 'DNA?' if f == 'DNA' and a % 2 else f) for c, a, b, f in rr))
num = {'hor': 'hor_1_%d(S3C1H2-A,B)', 'HSat2': 'hsat2_1_%d(x)', 'ct': 'ct_1_%d(p_arm)'}
open(C + 'chm13v2.0_censat_v2.1.bed', 'w').write(''.join('%s\t%d\t%d\t%s\t100\t.\t%d\t%d\t1,2,3\n' % (c, a, b, num[f] % i, a, b) for i, (c, a, b, f) in enumerate(rc)))
open(H + 'centromere/hg002v1.1_v2.0/hg002v1.1.cenSatv2.0.noheader.bed', 'w').write(''.join('%s\t%d\t%d\t%s\t0\t.\t%d\t%d\t1,2,3\n' % (c, a, b, {'hor': 'hor(S3)', 'HSat2': 'HSat2', 'ct': 'ct'}[f], a, b) for c, a, b, f in qc))
open(H + 'repeatmasker/README.txt', 'w').write('test\n')
sql = 'table bigRmskBed\n"Repeats"\n    (\n    string chrom; "c"\n    uint chromStart; "s"\n    uint chromEnd; "e"\n    string name; "n"\n    uint score; "s"\n    char[1] strand; "+"\n    uint thickStart; "a"\n    uint thickEnd; "b"\n    uint reserved; "r"\n    uint blockCount; "n"\n    lstring blockSizes; "z"\n    lstring blockStarts; "o"\n    uint id; "i"\n    lstring description; "d"\n    )\n'
for h in ('MATERNAL', 'PATERNAL'):
    v = []
    for i, (c, a, b, f) in enumerate(z for z in qr if z[0].endswith(h)):
        s, e = max(0, a - 30), min(b + 20, len(qry[c])); m = (b - a) // 2   # drawn with unaligned flanks, aligned part in two blocks
        v.append((c, s, e, '\t'.join(map(str, ['NM#%s/fm' % f, 9, '+', a, b, 0, 4, '%d,%d,%d,%d' % (a - s, m, b - a - m, e - b), '-1,%d,%d,-1' % (a - s, a - s + m), i, 'x']))))
    v.sort(key=lambda z: (z[0], z[1], z[2]))
    pybigtools.open(H + 'repeatmasker/hg002v1.1.%s.bb' % h.lower(), 'w').write({c: len(s) for c, s in qry.items() if c.endswith(h)}, iter(v), autosql=sql)
def part(ann, g, kind, skip):
    d = {c: ['nonrepeat' if kind == 'repeat' else 'unannotated'] * len(s) for c, s in g.items() if not (skip and c == 'chrM')}
    for c, a, b, f in ann:
        if c in d: d[c][a:b] = [f] * (b - a)
    for c in d:
        for i, z in enumerate(g[c]):
            if z == 'N': d[c][i] = 'gap'
    return d
import pickle; pickle.dump([part(rr, ref, 'repeat', 0), part(qr, qry, 'repeat', 1), part(rc, ref, 'region', 0), part(qc, qry, 'region', 1)], open(T + '/truth', 'wb'))
P
echo "$T/ref.fa" > "$T/list"; mkdir "$T/tmp"; "$HK" build-base -s 63 --input-file-list "$T/list" -o "$HKSB_RUNS/fallback/chm13.hksb" --external-memory "$T/tmp" 2> /dev/null
cd "$R"; L=$HKSB_RUNS/logs
bash scripts/fetch_labelsets.sh | tail -45; bash scripts/submit_labelsets.sh; cat "$L/build_intervals.out" "$L/labelsets.out"
python3 - "$T" <<'P'
import pickle, sys
T = sys.argv[1]; tr = pickle.load(open(T + '/truth', 'rb')); i = 0
for s in ('repeat', 'region'):
    for r in ('ref', 'query'):
        got = {}
        for l in open('%s/home/proj/hks-bench-runs/labelsets/%s/%s.bed' % (T, s, r)):
            c, a, b, z = l.split(); v = got.setdefault(c, []); assert len(v) == int(a); v.extend([z] * (int(b) - int(a)))
        assert got == tr[i], (s, r); i += 1
print('PARTITIONS_OK')
P
echo "--- resubmission"; bash scripts/submit_labelsets.sh; tail -1 "$L/labelsets.out"; cat "$T/calls"
