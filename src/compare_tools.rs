// compare_tools: two labellings of the same positions, scored by region.
//
// usage: compare_tools HIERARCHY SEQUENCE_NAMES REGIONS.bed K A.bed B.bed NAME
//   REGIONS.bed  sequence, start, end, region: sorted, no overlaps; positions outside count as "other"
//   A.bed B.bed  hks lookup or smooth format with misses, same k and the same query
// The right label is the chromosome in the sequence name. A k-mer belongs to the region of its middle base.
// right / higher (an ancestor of the right label, or any other inner node) / wrong (another chromosome) / none
use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{BufRead, BufReader};
struct In { r: BufReader<File>, held: Option<(usize, u64, u64, String)> }
impl In {
    fn new(p: &str) -> In { let mut x = In { r: BufReader::with_capacity(1 << 22, File::open(p).unwrap_or_else(|e| panic!("{p}: {e}"))), held: None }; x.held = x.read(); x }
    fn read(&mut self) -> Option<(usize, u64, u64, String)> {
        let mut l = String::new(); if self.r.read_line(&mut l).unwrap() == 0 { return None; }
        assert!(l.ends_with('\n'), "input is cut short"); let mut c = l.trim_end().split('\t');
        Some((c.next().unwrap().parse().unwrap(), c.next().unwrap().parse().unwrap(), c.next().unwrap().parse().unwrap(), c.next().unwrap().to_string()))
    }
    // class of every position of sequence q as (end, class) runs that start at 0 without gaps
    fn seq(&mut self, q: usize, f: &dyn Fn(&str) -> usize) -> Vec<(u64, usize)> {
        let mut v: Vec<(u64, usize)> = vec![]; let mut p = 0;
        while let Some(h) = self.held.take() {
            if h.0 != q { assert!(h.0 > q, "sequences out of order"); self.held = Some(h); break; }
            assert!(h.1 == p && h.2 > p, "sequence {q}: gap or overlap at {}", h.1); p = h.2;
            let c = f(&h.3); match v.last_mut() { Some(x) if x.1 == c => x.0 = p, _ => v.push((p, c)) }
            self.held = self.read();
        }
        v
    }
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 8 { eprintln!("usage: compare_tools HIERARCHY SEQUENCE_NAMES REGIONS.bed K A.bed B.bed NAME"); std::process::exit(2); }
    let mut inner: HashMap<String, bool> = HashMap::new();
    for l in std::fs::read_to_string(&a[1]).expect("hierarchy").lines() { let w: Vec<&str> = l.split_whitespace().collect(); if w.len() == 2 { inner.entry(w[0].into()).or_insert(false); inner.insert(w[1].into(), true); } }
    let names: Vec<String> = std::fs::read_to_string(&a[2]).expect("names").lines().map(|l| l.split_whitespace().next().unwrap().to_string()).collect();
    let mut reg: HashMap<String, Vec<(u64, u64, String)>> = HashMap::new();
    for l in BufReader::new(File::open(&a[3]).expect("regions")).lines() { let l = l.unwrap(); let c: Vec<&str> = l.split('\t').collect(); reg.entry(c[0].into()).or_default().push((c[1].parse().unwrap(), c[2].parse().unwrap(), c[3].into())); }
    let k: u64 = a[4].parse().unwrap(); let mid = (k - 1) / 2;
    let (mut x, mut y) = (In::new(&a[5]), In::new(&a[6]));
    let mut t: BTreeMap<String, [u64; 16]> = BTreeMap::new(); let mut long = [[0u64; 2]; 2]; let empty = vec![];
    for (q, n) in names.iter().enumerate() {
        let chr = n.split('_').next().unwrap(); if inner.get(chr) != Some(&false) { println!("{}\tleft_out\t{n}", a[7]); }
        let f = |l: &str| if l == "none" { 3 } else if l == chr { 0 } else if *inner.get(l).unwrap_or_else(|| panic!("unknown label {l}")) { 1 } else { 2 };
        let (u, v) = (x.seq(q, &f), y.seq(q, &f));
        assert!(!u.is_empty() && !v.is_empty() && u.last().unwrap().0 == v.last().unwrap().0, "{n}: the two files cover different positions");
        if inner.get(chr) != Some(&false) { continue; }
        let g = if ["chr13", "chr14", "chr15", "chr21", "chr22"].contains(&chr) { "acrocentric" } else { "other_chromosomes" };
        let z = reg.get(n).unwrap_or(&empty); let (mut i, mut j, mut r, mut p) = (0, 0, 0, 0u64); let mut run = (9usize, 0u64);
        let mut close = |run: (usize, u64)| if run.0 < 2 && run.1 >= 1000 { long[run.0][0] += 1; long[run.0][1] += run.1; };
        while i < u.len() {
            while r < z.len() && z[r].1 <= p + mid { r += 1; }
            let (name, stop) = if r < z.len() { if z[r].0 <= p + mid { (z[r].2.as_str(), z[r].1 - mid) } else { ("other", z[r].0 - mid) } } else { ("other", u64::MAX) };
            let e = u[i].0.min(v[j].0).min(stop); let (c, d) = (u[i].1, v[j].1);
            for key in ["total".to_string(), format!("group:{g}"), format!("region:{name}"), format!("{g}:{name}")] { t.entry(key).or_insert([0; 16])[c * 4 + d] += e - p; }
            let w = if c == 0 && d != 0 { 0 } else if d == 0 && c != 0 { 1 } else { 9 };
            if w == run.0 { run.1 += e - p; } else { close(run); run = (w, e - p); }
            p = e; if u[i].0 == p { i += 1; } if v[j].0 == p { j += 1; }
        }
        close(run);
    }
    assert!(x.held.is_none() && y.held.is_none(), "more sequences than names");
    for (key, m) in &t {
        let n: u64 = m.iter().sum(); let pc = |v: u64| 100.0 * v as f64 / n as f64;
        let ra = |c: usize| pc((0..4).map(|d| m[c * 4 + d]).sum()); let rb = |d: usize| pc((0..4).map(|c| m[c * 4 + d]).sum());
        println!("{}\t{key}\tpositions={n}\tA_right={:.3}\tA_higher={:.3}\tA_wrong={:.3}\tA_none={:.3}\tB_right={:.3}\tB_higher={:.3}\tB_wrong={:.3}\tB_none={:.3}\tonly_A={:.3}\tonly_B={:.3}",
            a[7], ra(0), ra(1), ra(2), ra(3), rb(0), rb(1), rb(2), rb(3), ra(0) - pc(m[0]), rb(0) - pc(m[0]));
    }
    for (s, l) in ["only_A", "only_B"].iter().zip(&long) { println!("{}\t{s}_runs_of_1kb_or_more\truns={}\tpositions={}", a[7], l[0], l[1]); }
    println!("{}\tCOMPARE_DONE", a[7]);
}
