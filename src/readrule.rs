// readrule: classify reads from per-k-mer labels with Kraken2's rule, and score the calls.
//
// usage: readrule TREE TAXIDS TRUTH READ_LEN NAME hks K:BED [K:BED ...]     (first K that matches labels a position)
//        readrule TREE TAXIDS TRUTH READ_LEN NAME kraken K OUTPUT
//        readrule TREE TAXIDS TRUTH READ_LEN NAME compare K BED OUTPUT       (label agreement, same k)
// Rule: score each label by the k-mers on its path to the root, take the best (ties: their LCA), then move up
// until the k-mers inside the clade are at least a share c of all k-mers in the read.
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};

struct T { names: Vec<String>, id: HashMap<String, usize>, par: Vec<usize>, dep: Vec<u32> }
const NO: usize = usize::MAX;
impl T {
    fn read(p: &str) -> T {
        let mut t = T { names: vec![], id: HashMap::new(), par: vec![], dep: vec![] };
        for l in std::fs::read_to_string(p).expect("tree").lines() {
            let w: Vec<&str> = l.split_whitespace().collect(); if w.is_empty() { continue; }
            let c = t.get(w[0]); let q = t.get(w[1]); assert!(t.par[c] == NO, "two parents"); t.par[c] = q;
        }
        t.dep = (0..t.names.len()).map(|mut i| { let mut d = 0; while t.par[i] != NO { i = t.par[i]; d += 1; } d }).collect(); t
    }
    fn get(&mut self, n: &str) -> usize {
        if let Some(&i) = self.id.get(n) { return i; }
        self.names.push(n.into()); self.par.push(NO); self.id.insert(n.into(), self.names.len() - 1); self.names.len() - 1
    }
    fn anc(&self, a: usize, mut b: usize) -> bool { while self.dep[b] > self.dep[a] { b = self.par[b]; } a == b }
    fn lca(&self, mut a: usize, mut b: usize) -> usize {
        while self.dep[a] > self.dep[b] { a = self.par[a]; } while self.dep[b] > self.dep[a] { b = self.par[b]; }
        while a != b { a = self.par[a]; b = self.par[b]; } a
    }
    // returns the call before the share is applied, and the share of k-mers inside each step up from it
    fn best(&self, h: &[(usize, u32)]) -> usize {
        let (mut m, mut s) = (NO, 0);
        for &(x, _) in h {
            let v: u32 = h.iter().filter(|y| self.anc(y.0, x)).map(|y| y.1).sum();
            if v > s { s = v; m = x } else if v == s && m != NO { m = self.lca(m, x) }
        }
        m
    }
    fn climb(&self, mut m: usize, h: &[(usize, u32)], total: u32, c: f64) -> usize {
        let need = (c * total as f64 - 1e-9).ceil() as u32;
        while m != NO { let v: u32 = h.iter().filter(|y| self.anc(m, y.0)).map(|y| y.1).sum(); if v >= need { return m; } m = self.par[m]; }
        NO
    }
}
struct Bed { r: BufReader<File>, l: String, q: usize, s: usize, e: usize, lab: usize, done: bool }
impl Bed {
    fn open(p: &str, t: &T) -> Bed { let mut b = Bed { r: BufReader::with_capacity(1 << 20, File::open(p).unwrap_or_else(|e| panic!("{p}: {e}"))), l: String::new(), q: 0, s: 0, e: 0, lab: NO, done: false }; b.next(t); b }
    fn next(&mut self, t: &T) {
        self.l.clear(); if self.r.read_line(&mut self.l).unwrap() == 0 { self.done = true; return; }
        assert!(self.l.ends_with('\n'), "last line cut short");
        let mut w = self.l.trim_end().split('\t'); let q = w.next().unwrap().parse().unwrap(); assert!(q >= self.q, "out of order");
        self.q = q; self.s = w.next().unwrap().parse().unwrap(); self.e = w.next().unwrap().parse().unwrap();
        let x = w.next().unwrap(); self.lab = if x == "none" { NO } else { *t.id.get(x).unwrap_or_else(|| panic!("label {x}")) };
    }
    fn fill(&mut self, q: usize, v: &mut [usize], t: &T) { while !self.done && self.q == q { for x in &mut v[self.s..self.e] { if *x == NO { *x = self.lab } } self.next(t); } }
}
struct Kraken { r: BufReader<File>, l: String, node: HashMap<u64, usize> }
impl Kraken {
    fn open(p: &str, ids: &str, t: &T) -> Kraken {
        let node = std::fs::read_to_string(ids).expect("taxids").lines().map(|l| { let (a, b) = l.split_once('\t').unwrap(); (a.parse().unwrap(), t.id[b]) }).collect();
        Kraken { r: BufReader::with_capacity(1 << 20, File::open(p).unwrap_or_else(|e| panic!("{p}: {e}"))), l: String::new(), node }
    }
    fn next(&mut self, v: &mut [usize]) -> usize { // fills labels, returns Kraken2's own call
        self.l.clear(); assert!(self.r.read_line(&mut self.l).unwrap() > 0, "Kraken2 output has too few reads");
        let w: Vec<&str> = self.l.trim_end().split('\t').collect(); let mut i = 0;
        for x in w[4].split_whitespace() {
            let (a, n) = x.split_once(':').unwrap(); let n: usize = n.parse().unwrap();
            let lab = if a == "0" || a == "A" { NO } else { self.node[&a.parse::<u64>().unwrap()] };
            for y in &mut v[i..i + n] { *y = lab } i += n;
        }
        assert!(i == v.len(), "Kraken2 printed {i} k-mers, expected {}", v.len());
        if w[0] == "C" { self.node[&w[2].parse::<u64>().unwrap()] } else { NO }
    }
}
#[derive(Default, Clone)]
struct S { n: u64, exact: u64, above: u64, below: u64, wrong: u64, none: u64 }
impl S {
    fn add(&mut self, t: &T, call: usize, truth: usize) {
        self.n += 1;
        if call == NO { self.none += 1 } else if call == truth { self.exact += 1 } else if t.anc(call, truth) { self.above += 1 } else if t.anc(truth, call) { self.below += 1 } else { self.wrong += 1 }
    }
}
fn main() {
    let a: Vec<String> = std::env::args().collect(); assert!(a.len() >= 8, "see the source for usage");
    let t = T::read(&a[1]); let len: usize = a[4].parse().unwrap(); let name = &a[5];
    let truth: Vec<(String, usize)> = std::fs::read_to_string(&a[3]).expect("truth").lines().map(|l| { let w: Vec<&str> = l.split('\t').collect(); (w[0].to_string(), t.id[w[1]]) }).collect();
    let groups = ["strain", "species", "genus"]; let gi = |g: &str| groups.iter().position(|x| *x == g).expect("group");
    if a[6] == "compare" {
        let k: usize = a[7].parse().unwrap(); let mut b = Bed::open(&a[8], &t); let mut kr = Kraken::open(&a[9], &a[2], &t);
        let (mut u, mut v) = (vec![NO; len - k + 1], vec![NO; len - k + 1]); let mut c = [0u64; 6];
        for q in 0..truth.len() {
            u.fill(NO); b.fill(q, &mut u, &t); kr.next(&mut v);
            for (&x, &y) in u.iter().zip(&v) {
                let i = if x == NO && y == NO { 0 } else if x == NO { 1 } else if y == NO { 2 } else if x == y { 3 } else if t.anc(y, x) { 4 } else { 5 }; c[i] += 1;
            }
        }
        assert!(b.done, "more reads in the bed file than in the truth");
        for (n, x) in ["both_absent", "only_kraken", "only_hks", "same_label", "kraken_less_specific", "kraken_other_label"].iter().zip(c) { println!("{name}\tkmers\t{n}\t{x}"); }
        println!("{name}\tREADRULE_DONE"); return;
    }
    let shares: Vec<f64> = (0..=20).map(|i| i as f64 * 0.05).collect();
    let mut sc = vec![vec![S::default(); 3]; shares.len()]; let mut own = vec![S::default(); 3]; let mut hit = [[0u64; 2]; 3]; let mut differ = 0u64;
    let (mut beds, mut kr, kmin) = if a[6] == "hks" {
        let p: Vec<(usize, &str)> = a[7..].iter().map(|x| { let (k, f) = x.split_once(':').unwrap(); (k.parse().unwrap(), f) }).collect();
        (p.iter().map(|x| Bed::open(x.1, &t)).collect::<Vec<_>>(), None, p.iter().map(|x| x.0).min().unwrap())
    } else { assert!(a[6] == "kraken"); (vec![], Some(Kraken::open(&a[8], &a[2], &t)), a[7].parse().unwrap()) };
    let mut v = vec![NO; len - kmin + 1]; let mut h: Vec<(usize, u32)> = vec![];
    for (q, (g, tr)) in truth.iter().enumerate() {
        let g = gi(g); v.fill(NO); let mut mine = NO;
        for b in beds.iter_mut() { b.fill(q, &mut v, &t); }
        if let Some(k) = kr.as_mut() { mine = k.next(&mut v); own[g].add(&t, mine, *tr); }
        h.clear(); for &x in &v { if x != NO { match h.iter_mut().find(|y| y.0 == x) { Some(y) => y.1 += 1, None => h.push((x, 1)) } } }
        hit[g][0] += h.iter().map(|x| x.1 as u64).sum::<u64>(); hit[g][1] += v.len() as u64;
        let m = t.best(&h);
        for (i, &c) in shares.iter().enumerate() { let x = t.climb(m, &h, v.len() as u32, c); sc[i][g].add(&t, x, *tr); if i == 0 && kr.is_some() && x != mine { differ += 1; } }
    }
    for b in &beds { assert!(b.done, "more reads in a bed file than in the truth"); }
    let show = |k: String, s: &[S]| for (g, x) in groups.iter().zip(s) { println!("{name}\t{k}\t{g}\treads={}\texact={}\tabove={}\tbelow={}\twrong={}\tnone={}", x.n, x.exact, x.above, x.below, x.wrong, x.none); };
    for (c, s) in shares.iter().zip(&sc) { show(format!("share={c:.2}"), s); }
    if kr.is_some() { show("own_call".into(), &own); println!("{name}\town_call_differs_from_rule\t{differ}"); }
    for (g, x) in groups.iter().zip(hit) { println!("{name}\tkmers_matched\t{g}\t{:.3}", 100.0 * x[0] as f64 / x[1].max(1) as f64); }
    println!("{name}\tREADRULE_DONE");
}
