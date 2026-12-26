// ladder: label each position with the first k in a list whose k-mer is in the index, and score the labels.
//
// usage: ladder HIERARCHY CONTIG_NAMES OUT.bed|- NAME K1:FILE1 [K2:FILE2 ...]
//   HIERARCHY     "child parent" lines, as given to hks
//   CONTIG_NAMES  one query sequence name per line, in query order (truth = leading chr1..chr22, chrX, chrY, chrM)
//   FILEi         hks lookup or smooth output: query rank, start, end, label ("none" = miss), sorted
//   OUT.bed       combined labels in the same format, or - for none
// Prints tab-separated key/value lines starting with NAME.
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};

struct Tree { names: Vec<String>, id: HashMap<Vec<u8>, usize>, parent: Vec<usize>, leaf: Vec<bool> }
impl Tree {
    fn read(p: &str) -> Tree {
        let mut t = Tree { names: vec![], id: HashMap::new(), parent: vec![], leaf: vec![] };
        for l in std::fs::read_to_string(p).expect("hierarchy").lines() {
            let w: Vec<&str> = l.split_whitespace().collect();
            if w.is_empty() { continue; }
            assert!(w.len() == 2, "bad hierarchy line {l:?}");
            let c = t.get(w[0]); let p = t.get(w[1]);
            assert!(t.parent[c] == usize::MAX, "two parents for {}", w[0]);
            t.parent[c] = p; t.leaf[p] = false;
        }
        t
    }
    fn get(&mut self, n: &str) -> usize {
        if let Some(&i) = self.id.get(n.as_bytes()) { return i; }
        let i = self.names.len();
        self.names.push(n.to_string()); self.id.insert(n.as_bytes().to_vec(), i);
        self.parent.push(usize::MAX); self.leaf.push(true); i
    }
    fn is_ancestor_or_self(&self, a: usize, mut b: usize) -> bool {
        loop { if a == b { return true; } b = self.parent[b]; if b == usize::MAX { return false; } }
    }
}

const MISS: usize = usize::MAX;
struct Reader { r: BufReader<File>, line: Vec<u8>, path: String, q: u64, s: u64, e: u64, lab: usize, done: bool }
impl Reader {
    fn open(path: &str, t: &Tree) -> Reader {
        let f = File::open(path).unwrap_or_else(|e| panic!("{path}: {e}"));
        let mut x = Reader { r: BufReader::with_capacity(1 << 22, f), line: vec![], path: path.to_string(), q: 0, s: 0, e: 0, lab: MISS, done: false };
        x.next(t); x
    }
    fn next(&mut self, t: &Tree) {
        self.line.clear();
        if self.r.read_until(b'\n', &mut self.line).expect("read") == 0 { self.done = true; return; }
        assert!(self.line.last() == Some(&b'\n'), "{}: last line is cut short", self.path);
        self.line.pop();
        let num = |b: Option<&[u8]>| -> u64 { std::str::from_utf8(b.expect("column")).unwrap().parse().expect("number") };
        let mut c = self.line.split(|&b| b == b'\t');
        let (q, s, e) = (num(c.next()), num(c.next()), num(c.next()));
        let l = c.next().expect("label");
        assert!(s < e && (q > self.q || (q == self.q && s >= self.e) || self.e == 0), "{}: intervals out of order", self.path);
        self.lab = if l == b"none" { MISS } else { *t.id.get(l).unwrap_or_else(|| panic!("unknown label {:?}", String::from_utf8_lossy(l))) };
        self.q = q; self.s = s; self.e = e;
    }
}

#[derive(Default, Clone)]
struct Count { all: u64, novel: u64, multi: u64, leaf: u64, right: u64, acro: u64, sex: u64 }
impl Count {
    fn add(&mut self, o: &Count) {
        self.all += o.all; self.novel += o.novel; self.multi += o.multi; self.leaf += o.leaf;
        self.right += o.right; self.acro += o.acro; self.sex += o.sex;
    }
}

fn truth(name: &str) -> Option<String> {
    let r = name.strip_prefix("chr")?;
    let d: String = r.chars().take_while(|c| c.is_ascii_digit()).collect();
    let c = if d.is_empty() { r.chars().next().filter(|c| "XYM".contains(*c))?.to_string() } else { d };
    match r[c.len()..].chars().next() { None | Some('_') | Some(' ') | Some('\t') => Some(format!("chr{c}")), _ => None }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() < 6 { eprintln!("usage: ladder HIERARCHY CONTIG_NAMES OUT.bed|- NAME K:FILE [K:FILE ...]"); std::process::exit(2); }
    let t = Tree::read(&a[1]);
    let contigs: Vec<String> = std::fs::read_to_string(&a[2]).expect("names").lines().map(|s| s.to_string()).collect();
    let tr: Vec<Option<usize>> = contigs.iter().map(|c| truth(c).and_then(|n| t.id.get(n.as_bytes()).copied())).collect();
    for (c, x) in contigs.iter().zip(&tr) { if x.is_none() { println!("{}\texcluded_contig\t{}", a[4], c); } }
    let mut out = if a[3] == "-" { None } else { Some(BufWriter::with_capacity(1 << 22, File::create(&a[3]).expect("output"))) };
    let name = &a[4];
    let ks: Vec<&str> = a[5..].iter().map(|x| x.split_once(':').expect("K:FILE").0).collect();
    let mut f: Vec<Reader> = a[5..].iter().map(|x| Reader::open(x.split_once(':').unwrap().1, &t)).collect();
    let acro: Vec<bool> = t.names.iter().map(|n| ["chr13", "chr14", "chr15", "chr21", "chr22"].contains(&n.as_str())).collect();
    let sex: Vec<bool> = t.names.iter().map(|n| n == "chrX" || n == "chrY").collect();
    let mut per_contig = vec![Count::default(); contigs.len()];
    let mut per_tier = vec![Count::default(); f.len()];
    let (mut violations, mut seen) = (0u64, 0usize);
    while let Some(q) = f.iter().filter(|r| !r.done).map(|r| r.q).min() {
        let qi = q as usize; assert!(qi < contigs.len(), "query rank {q} has no name"); seen += 1;
        let mut pos = 0u64; let mut pend: Option<(u64, u64, usize)> = None;
        loop {
            let mut nxt = u64::MAX; let mut hit: Option<usize> = None; let mut covered = false;
            for (i, r) in f.iter().enumerate() {
                if r.done || r.q != q { continue; }
                if r.s > pos { nxt = nxt.min(r.s); continue; }
                covered = true; nxt = nxt.min(r.e);
                if r.lab != MISS && hit.is_none() { hit = Some(i); }
            }
            if nxt == u64::MAX { break; }
            if covered {
                let n = nxt - pos;
                // a shorter k-mer at the same start must be present, with the same label or an ancestor
                let mut above: Option<usize> = None;
                for r in f.iter() {
                    if r.done || r.q != q || r.s > pos { continue; }
                    if let Some(u) = above { if r.lab == MISS || !t.is_ancestor_or_self(r.lab, u) { violations += n; break; } }
                    if r.lab != MISS { above = Some(r.lab); }
                }
                let lab = hit.map_or(MISS, |i| f[i].lab);
                if let Some(tv) = tr[qi] {
                    let mut c = Count { all: n, ..Default::default() };
                    if lab == MISS { c.novel = n } else if !t.leaf[lab] { c.multi = n } else {
                        c.leaf = n;
                        if lab == tv { c.right = n } else if acro[lab] && acro[tv] { c.acro = n } else if sex[lab] && sex[tv] { c.sex = n }
                    }
                    per_contig[qi].add(&c);
                    if let Some(i) = hit { per_tier[i].add(&c); }
                }
                if let Some(o) = out.as_mut() {
                    pend = match pend {
                        Some((s, e, l)) if e == pos && l == lab => Some((s, nxt, l)),
                        old => { if let Some(p) = old { put(o, q, p, &t); } Some((pos, nxt, lab)) }
                    };
                }
            }
            pos = nxt;
            for r in f.iter_mut() { while !r.done && r.q == q && r.e <= pos { r.next(&t); } }
        }
        if let (Some(o), Some(p)) = (out.as_mut(), pend) { put(o, q, p, &t); }
    }
    if let Some(mut o) = out { o.flush().expect("write"); }
    let mut all = Count::default(); for c in &per_contig { all.add(c); }
    let pc = |x: u64, y: u64| if y == 0 { 0.0 } else { 100.0 * x as f64 / y as f64 };
    let show = |k: &str, c: &Count| {
        println!("{name}\t{k}\tpositions={}\tspecific={:.3}\tmultigroup={:.3}\tnovel={:.3}\taccuracy={:.4}\tconcordance={:.3}\tadj_accuracy={:.4}\twrong={}\tacro_swap={}\tsex_swap={}",
            c.all, pc(c.leaf, c.all), pc(c.multi, c.all), pc(c.novel, c.all), pc(c.right, c.leaf), pc(c.right, c.all),
            pc(c.right, c.leaf - c.acro - c.sex), c.leaf - c.right, c.acro, c.sex);
    };
    show("total", &all);
    if f.len() > 1 { for (k, c) in ks.iter().zip(&per_tier) { println!("{name}\tshare_from_k{k}\t{:.3}", pc(c.all, all.all)); show(&format!("from_k{k}"), c); } }
    println!("{name}\tancestor_violations\t{violations}");
    println!("{name}\tsequences\t{seen} of {}", contigs.len());
    for (n, c) in contigs.iter().zip(&per_contig) { if c.all > 0 { show(&format!("contig:{n}"), c); } }
    println!("{name}\tLADDER_DONE");
}
fn put(o: &mut BufWriter<File>, q: u64, p: (u64, u64, usize), t: &Tree) {
    let l = if p.2 == MISS { "none" } else { t.names[p.2].as_str() };
    writeln!(o, "{q}\t{}\t{}\t{l}", p.0, p.1).expect("write");
}
