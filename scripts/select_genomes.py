#!/usr/bin/env python3
"""select_genomes.py HumGut2.tsv FNA_DIR OUT_DIR TARGET CAP SEED

Chooses genomes to index and genomes to hold out, and writes the species tree.
Pool: completeness >= 90 and contamination <= 5, or RefSeq without a quality value; named species; file present.
Families are added in random order until about TARGET genomes are indexed, at most CAP per species. In each family:
  genus   one genus is held out if at least two genera remain
  species one species per remaining genus is held out if at least two species remain
  strain  one genome per remaining species is held out if at least one remains
Writes indexed.tsv (species, file), heldout.tsv (group, truth node, own species, file), tree.txt, species.txt.
"""
import collections, csv, os, random, sys
tsv, fna, out, target, cap, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
rnd = random.Random(seed)
def num(x):
    try: return float(x)
    except ValueError: return None
present = set(os.listdir(fna))
pool = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(list)))
lineage = {}; skipped = collections.Counter()
for r in csv.DictReader(open(tsv), delimiter='\t'):
    t = [x.strip().replace(' ', '_') for x in r['gtdb_taxonomy'].split(';')]
    a, b = num(r['completeness']), num(r['contamination'])
    if len(t) != 7 or any(len(x) < 4 for x in t): skipped['no full name'] += 1; continue
    if a is None or b is None:
        if r['source'] != 'RefSeq': skipped['no quality value'] += 1; continue
    elif a < 90 or b > 5: skipped['low quality'] += 1; continue
    if r['genome_file'] not in present: skipped['file missing'] += 1; continue
    if lineage.setdefault(t[6], t) != t: sys.exit('two lineages for ' + t[6])
    pool[t[4]][t[5]][t[6]].append(r['genome_file'])
indexed, held = [], []
fams = sorted(pool); rnd.shuffle(fams); used = 0
for f in fams:
    size = sum(min(len(v), cap) for g in pool[f].values() for v in g.values())
    if len(indexed) >= target: break
    if len(indexed) + size > 1.3 * target: continue
    used += 1
    genera = sorted(pool[f]); rnd.shuffle(genera)
    if len(genera) >= 3:
        g = genera.pop(); s = rnd.choice(sorted(pool[f][g])); held.append(('genus', f, s, rnd.choice(sorted(pool[f][g][s]))))
    for g in genera:
        sp = sorted(pool[f][g]); rnd.shuffle(sp)
        if len(sp) >= 3:
            s = sp.pop(); held.append(('species', g, s, rnd.choice(sorted(pool[f][g][s]))))
        for s in sp:
            v = sorted(pool[f][g][s]); rnd.shuffle(v)
            if len(v) >= 2: held.append(('strain', s, s, v.pop()))
            indexed += [(s, x) for x in v[:cap]]
nodes = {}; species = sorted({s for s, _ in indexed})
for s in species:
    path = ['root'] + lineage[s]
    for p, c in zip(path, path[1:]):
        if nodes.setdefault(c, p) != p: sys.exit('two parents for ' + c)
for g, truth, s, x in held:
    if truth not in nodes: sys.exit('truth node %s is not in the tree' % truth)
    if (g != 'strain') == (s in nodes): sys.exit('held-out species %s is wrongly in or out of the index' % s)
if {x for _, x in indexed} & {h[3] for h in held}: sys.exit('a held-out genome is indexed')
os.makedirs(out, exist_ok=True)
def write(name, rows):
    with open(os.path.join(out, name), 'w') as f: f.writelines('\t'.join(r) + '\n' for r in rows)
write('indexed.tsv', sorted(indexed)); write('heldout.tsv', held); write('species.txt', [(s,) for s in species])
write('tree.txt', [('%s %s' % x,) for x in nodes.items()])
print('skipped', dict(skipped)); print('families used %d of %d' % (used, len(fams)))
print('indexed genomes %d, species %d, tree nodes %d' % (len(indexed), len(species), len(nodes) + 1))
print('held out', dict(collections.Counter(h[0] for h in held)))
