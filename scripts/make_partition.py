#!/usr/bin/env python3
"""Turns repeat or satellite annotation into a partition of a genome: sequence, start, end, label.

make_partition.py show FILE.bb                      field names and first records of a bigBed file
make_partition.py tally repeat|region FILE...       annotation names and the labels they are given
make_partition.py repeat|region ref|query GENOME.fa[.gz] OUT.bed FILE...

Bases without annotation get the default label; N gets "gap". Overlaps go to the label that comes first in ORDER.
For a query genome, sequences without annotation, chrM and chrEBV are left out. Standard library only.
"""
import collections, gzip, os, re, struct, sys, zlib
from array import array

# KaryoScope's classes and priorities, highest first
ORDER = {'repeat': 'rRNA scRNA snRNA srpRNA tRNA Satellite RC Retroposon DNA LTR SINE LINE Simple_repeat Low_complexity Unknown'.split(),
         'region': 'active_hor hor dhor mixedAlpha mon HSat1A HSat1B HSat2 HSat3 bSat gSat rDNA cenSat ct'.split()}
DEFAULT = {'repeat': 'nonrepeat', 'region': 'unannotated'}
REGION = {x.lower(): x for x in ORDER['region']}

def label(kind, name):
    """name -> label, 'gap', or None if it is not known"""
    if kind == 'repeat':
        n = name.rstrip('?')
        return n if n in ORDER['repeat'] else None
    n = re.sub(r'(_\d+)+$', '', name.split('(')[0].strip()).lower()
    return 'gap' if n == 'gap' else REGION.get(n)

class BigBed:
    def __init__(self, path):
        self.f = open(path, 'rb'); h = self.f.read(64)
        for self.e in '<>':
            if struct.unpack(self.e + 'I', h[:4])[0] == 0x8789F2EB: break
        else: sys.exit('%s is not a bigBed file' % path)
        _, _, _, ct, _, self.index, _, _, sql, _, self.packed, _ = struct.unpack(self.e + 'IHHQQQHHQQIQ', h)
        self.f.seek(sql); t = b''
        while sql and b'\0' not in t:
            x = self.f.read(4096)
            if not x: break
            t += x
        self.sql = t.split(b'\0')[0].decode('latin1')
        self.fields = re.findall(r'^\s*[\w\[\]]+\s+(\w+)\s*;', self.sql, re.M)
        _, _, self.ks, _, _, _ = self.get(ct, 'IIIIQQ'); self.chroms = {}; self.names(ct + 32)
    def get(self, at, fmt):
        self.f.seek(at); return struct.unpack(self.e + fmt, self.f.read(struct.calcsize('<' + fmt)))
    def names(self, at):
        leaf, _, n = self.get(at, 'BBH'); w = self.ks + 8; self.f.seek(at + 4); b = self.f.read(n * w)
        for i in range(n):
            r = b[i * w:(i + 1) * w]
            if leaf: self.chroms[struct.unpack(self.e + 'I', r[self.ks:self.ks + 4])[0]] = r[:self.ks].rstrip(b'\0').decode()
            else: self.names(struct.unpack(self.e + 'Q', r[self.ks:])[0])
    def blocks(self, at):
        leaf, _, n = self.get(at, 'BBH'); w = 32 if leaf else 24; self.f.seek(at + 4); b = self.f.read(n * w)
        for i in range(n):
            r = b[i * w:(i + 1) * w]
            if leaf: yield struct.unpack(self.e + 'QQ', r[16:])
            else: yield from self.blocks(struct.unpack(self.e + 'Q', r[16:])[0])
    def rows(self):
        """sequence, start, end, list of the other columns"""
        for off, size in self.blocks(self.index + 48):
            self.f.seek(off); b = self.f.read(size); p = 0
            if self.packed: b = zlib.decompress(b)
            while p < len(b):
                c, s, e = struct.unpack_from(self.e + 'III', b, p); q = b.index(b'\0', p + 12)
                yield self.chroms[c], s, e, b[p + 12:q].decode('latin1').split('\t'); p = q + 1

def rows(kind, path):
    """sequence, start, end, annotation name"""
    if path.endswith('.bb'):
        bb = BigBed(path); need = ['name', 'thickStart', 'thickEnd', 'blockCount', 'blockSizes', 'blockStarts']
        if kind != 'repeat' or any(x not in bb.fields for x in need): sys.exit('%s: unexpected fields %s' % (path, bb.fields))
        nm, ts, te, bc, bz, bs = [bb.fields.index(x) - 3 for x in need]
        for c, s, e, r in bb.rows():
            if '#' not in r[nm]: sys.exit('%s: no class in the name %r' % (path, r[nm]))
            cl = r[nm].split('#')[1].split('/')[0]; z = r[bz].rstrip(',').split(','); o = r[bs].rstrip(',').split(',')
            if not len(z) == len(o) == int(r[bc]): sys.exit('%s: block lists differ in length at %s %d' % (path, c, s))
            a, b = int(r[ts]), int(r[te]); found = 0
            for x, y in zip(o, z):      # start -1 marks repeat sequence that is not aligned here
                x, y = int(x), int(y)
                if x < 0 or y <= 0: continue
                if s + x < a or s + x + y > b: sys.exit('%s: block outside the aligned part at %s %d' % (path, c, s))
                found += 1; yield c, s + x, s + x + y, cl
            if not found: sys.exit('%s: no aligned block at %s %d' % (path, c, s))
        return
    with open(path, encoding='latin1') as f:
        for l in f:
            if l.startswith(('track', 'browser', '#')) or not l.strip(): continue
            w = l.rstrip('\n').split('\t')
            yield w[0], int(w[1]), int(w[2]), w[6] if kind == 'repeat' else w[3]

def fasta(path):
    name, parts = None, []
    with (gzip.open if path.endswith('.gz') else open)(path, 'rb') as f:
        for l in f:
            if l[:1] == b'>':
                if name: yield name, b''.join(parts)
                name, parts = l[1:].split()[0].decode(), []
            else: parts.append(l.strip())
    if name: yield name, b''.join(parts)

def main():
    a = sys.argv[1:]
    if len(a) == 2 and a[0] == 'show':
        b = BigBed(a[1]); print(b.sql.strip()); print('sequences:', ' '.join(sorted(b.chroms.values())[:4]), '... %d' % len(b.chroms))
        for i, r in enumerate(b.rows()):
            if i == 3: break
            print(r)
        return
    if len(a) >= 3 and a[0] == 'tally':
        t = collections.Counter((label(a[1], n) or 'NOT KNOWN', re.sub(r'(_\d+)+$', '', n.split('(')[0])) for p in a[2:] for _, _, _, n in rows(a[1], p))
        for (l, n), c in sorted(t.items()): print('%-14s %-20s %d' % (l, n, c))
        if any(l == 'NOT KNOWN' for l, _ in t): sys.exit('some annotation names are not known')
        return
    if len(a) < 5 or a[0] not in ORDER or a[1] not in ('ref', 'query'): sys.exit(__doc__)
    kind, role, genome, out = a[:4]; order = ORDER[kind]; code = {l: i + 1 for i, l in enumerate(order)}; code['gap'] = 255
    ann = {}; unknown = collections.Counter(); n = 0
    for p in a[4:]:
        side = '_MATERNAL' if '.maternal.' in p else '_PATERNAL' if '.paternal.' in p else ''
        for c, s, e, name in rows(kind, p):
            n += 1; l = label(kind, name)
            if l is None:
                unknown[name] += 1
                if kind == 'region': sys.exit('unknown satellite name %r in %s' % (name, p))
                l = 'Unknown'
            if side and not c.endswith(side): c += side
            ann.setdefault(c, {}).setdefault(code[l], array('q')).extend((s, e))
    print('%d annotations on %d sequences; names not known: %s' % (n, len(ann), dict(unknown) or 'none'))
    if sum(unknown.values()) > .005 * n: sys.exit('too many unknown names')
    names = [DEFAULT[kind]] + order; bases = collections.Counter(); over = 0; seen = set(); left = []
    with open(out + '.part', 'w') as o:
        for c, q in fasta(genome):
            if role == 'query' and (c not in ann or re.match(r'chr(M|EBV)', c)): left.append(c); continue
            seen.add(c); v = bytearray(len(q)); d = ann.get(c, {})
            for k in sorted(d, reverse=True):          # lowest priority first, so higher ones overwrite
                z = d[k]
                for i in range(0, len(z), 2):
                    s, e = z[i], z[i + 1]
                    if not 0 <= s < e <= len(q): sys.exit('%s %d %d is outside the sequence (%d)' % (c, s, e, len(q)))
                    v[s:e] = bytes((k,)) * (e - s); over += e - s
            for m in re.finditer(rb'[^ACGTacgt]+', q): v[m.start():m.end()] = b'\xff' * (m.end() - m.start())
            for m in re.finditer(rb'(.)\1*', v, re.S):
                k = v[m.start()]; l = 'gap' if k == 255 else names[k]; bases[l] += m.end() - m.start()
                o.write('%s\t%d\t%d\t%s\n' % (c, m.start(), m.end(), l))
    miss = [c for c in ann if c not in seen and not re.match(r'chr(M|EBV)', c)]
    if miss: sys.exit('annotated sequences not in the genome: %s' % ' '.join(miss[:10]))
    tot = sum(bases.values()); ov = over - (tot - bases[names[0]])
    print('left out: %s; overlapping annotation: %d bases' % (' '.join(left) or 'none', max(ov, 0)))
    for l, b in bases.most_common(): print('share\t%s\t%.4f' % (l, 100. * b / tot))
    os.rename(out + '.part', out); print('PARTITION_DONE')
main()
