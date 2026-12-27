// score_regions: compare HKS labels with a partition of the query genome, class by class.
//
// usage: score_regions HIERARCHY SEQUENCE_NAMES TRUTH.bed K LABELS.bed NAME
//   SEQUENCE_NAMES  one query sequence name per line, in query order
//   TRUTH.bed       sequence, start, end, label: sorted, no overlaps. Bases not covered, or labelled "gap", are left out.
//   LABELS.bed      hks lookup or smooth output with misses: query rank, k-mer start, end, label
// A label belongs to the last base of its k-mer. exact = same label, compatible = an ancestor, wrong = any other,
// novel = not in the index. f1 is per class, over exact labels.
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 7 { eprintln!("usage: score_regions HIERARCHY SEQUENCE_NAMES TRUTH.bed K LABELS.bed NAME"); std::process::exit(2); }
    let (mut id, mut names, mut par): (HashMap<String, usize>, Vec<String>, Vec<usize>) = (HashMap::new(), vec![], vec![]);
    let mut leaf = vec![];
    for l in std::fs::read_to_string(&a[1]).expect("hierarchy").lines() {
        let w: Vec<&str> = l.split_whitespace().collect(); if w.is_empty() { continue; }
        let x: Vec<usize> = w.iter().map(|n| *id.entry(n.to_string()).or_insert_with(|| { names.push(n.to_string()); par.push(usize::MAX); leaf.push(true); names.len() - 1 })).collect();
        par[x[0]] = x[1]; leaf[x[1]] = false;
    }
    let n = names.len(); let k: u64 = a[4].parse().expect("K");
    let anc = |x: usize, mut y: usize| { while y != usize::MAX { if x == y { return true; } y = par[y]; } false };
    let qn: Vec<String> = std::fs::read_to_string(&a[2]).expect("names").lines().map(|l| l.split_whitespace().next().unwrap().to_string()).collect();
    let mut truth: HashMap<String, Vec<(u64, u64, usize)>> = HashMap::new();
    for l in BufReader::with_capacity(1 << 22, File::open(&a[3]).expect("truth")).lines() {
        let l = l.unwrap(); let c: Vec<&str> = l.split('\t').collect(); if c[3] == "gap" { continue; }
        let v = truth.entry(c[0].to_string()).or_default(); let b: u64 = c[1].parse().unwrap();
        assert!(v.last().map_or(true, |x: &(u64, u64, usize)| x.1 <= b), "truth out of order at {l}");
        v.push((b, c[2].parse().unwrap(), *id.get(c[3]).unwrap_or_else(|| panic!("unknown label {}", c[3]))));
    }
    for t in truth.keys() { assert!(qn.contains(t), "truth sequence {t} is not in the query"); }
    let mut m = vec![0u64; n * (n + 1)]; // truth x (label or n = novel)
    let empty = vec![]; let (mut q, mut t, mut i, mut last, mut line) = (usize::MAX, &empty, 0, 0u64, Vec::new());
    let mut r = BufReader::with_capacity(1 << 22, File::open(&a[5]).expect("labels")); let mut seen = 0;
    loop {
        line.clear(); if r.read_until(b'\n', &mut line).unwrap() == 0 { break; }
        assert!(line.pop() == Some(b'\n'), "labels cut short");
        let s = std::str::from_utf8(&line).unwrap(); let mut c = s.split('\t');
        let (x, b, e): (usize, u64, u64) = (c.next().unwrap().parse().unwrap(), c.next().unwrap().parse().unwrap(), c.next().unwrap().parse().unwrap());
        let l = match c.next().unwrap() { "none" => n, z => *id.get(z).unwrap_or_else(|| panic!("unknown label {z}")) };
        if x != q { assert!(q == usize::MAX || x > q, "labels out of order"); q = x; t = truth.get(&qn[q]).unwrap_or(&empty); i = 0; last = 0; seen += 1; }
        assert!(b >= last && b < e, "labels out of order"); last = e;
        let (b, e) = (b + k - 1, e + k - 1);
        while i < t.len() && t[i].1 <= b { i += 1; }
        let mut j = i;
        while j < t.len() && t[j].0 < e { m[t[j].2 * (n + 1) + l] += e.min(t[j].1) - b.max(t[j].0); if t[j].1 > e { break; } j += 1; }
    }
    let pc = |x: u64, y: u64| if y == 0 { 0.0 } else { 100.0 * x as f64 / y as f64 };
    let mut tot = [0u64; 5]; let mut f = vec![];
    let mut rows = vec![];
    for z in 0..n { if !leaf[z] { continue; }
        let mut c = [0u64; 5]; // all exact compatible wrong novel
        for l in 0..=n { let v = m[z * (n + 1) + l]; c[0] += v; c[if l == z { 1 } else if l == n { 4 } else if anc(l, z) { 2 } else { 3 }] += v; }
        let called: u64 = (0..n).map(|y| m[y * (n + 1) + z]).sum();
        let f1 = if c[0] + called == 0 { 0.0 } else { 200.0 * c[1] as f64 / (c[0] + called) as f64 };
        if c[0] > 0 { f.push(f1); }
        for i in 0..5 { tot[i] += c[i]; }
        rows.push((format!("class:{}", names[z]), c, f1, called));
    }
    let show = |w: &str, c: &[u64; 5], f1: f64, called: u64| println!("{}\t{w}\tbases={}\texact={:.3}\tcompatible={:.3}\twrong={:.3}\tnovel={:.3}\tf1={:.3}\tcalled={called}", a[6], c[0], pc(c[1], c[0]), pc(c[2], c[0]), pc(c[3], c[0]), pc(c[4], c[0]), f1);
    show("total", &tot, f.iter().sum::<f64>() / f.len().max(1) as f64, tot[1] + tot[3]);
    for (w, c, f1, called) in &rows { show(w, c, *f1, *called); }
    println!("{}\tsequences\t{seen} of {}", a[6], qn.len());
    println!("{}\tSCORE_DONE", a[6]);
}
