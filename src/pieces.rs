// pieces: cut a genome into the sequences whose s-mers END in intervals of each label.
//
// usage: pieces GENOME.fa PARTITION.bed NAMES S OUTDIR
//   PARTITION.bed  sequence, start, end, label: sorted, no overlaps, covering each sequence completely
//   NAMES          one label per line; OUTDIR/<line number from 0>.fna is written for each
// A k-mer then gets the label of its last base in the direction it is read, for every k <= s. Both strands are
// written here, so use the files with `hks add-feature-set --forward-only`.
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 6 { eprintln!("usage: pieces GENOME.fa PARTITION.bed NAMES S OUTDIR"); std::process::exit(2); }
    let s: usize = a[4].parse().expect("S");
    let names: Vec<String> = std::fs::read_to_string(&a[3]).expect("names").lines().map(|x| x.to_string()).collect();
    let id: HashMap<&str, usize> = names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
    let mut part: HashMap<String, Vec<(usize, usize, usize)>> = HashMap::new();
    for l in BufReader::new(File::open(&a[2]).expect("partition")).lines() {
        let l = l.unwrap(); let c: Vec<&str> = l.split('\t').collect();
        let v = part.entry(c[0].to_string()).or_default(); let (b, e): (usize, usize) = (c[1].parse().unwrap(), c[2].parse().unwrap());
        assert!(b < e && b == v.last().map_or(0, |x: &(usize, usize, usize)| x.1), "gap or overlap at {l}");
        v.push((b, e, *id.get(c[3]).unwrap_or_else(|| panic!("unknown label {}", c[3]))));
    }
    let mut out: Vec<BufWriter<File>> = (0..names.len()).map(|i| BufWriter::with_capacity(1 << 20, File::create(format!("{}/{i}.fna", a[5])).expect("output"))).collect();
    let mut bases = vec![0usize; names.len()]; let mut seen = 0;
    let mut work = |name: &str, q: &[u8]| {
        let v = part.get(name).unwrap_or_else(|| panic!("{name} is not in the partition")); seen += 1;
        assert!(v.last().unwrap().1 == q.len(), "partition of {name} does not end at {}", q.len());
        for &(b, e, l) in v {
            bases[l] += e - b; let o = &mut out[l];
            o.write_all(b">\n").unwrap(); o.write_all(&q[b.saturating_sub(s - 1)..e]).unwrap(); o.write_all(b"\n>\n").unwrap();
            let r: Vec<u8> = q[b..(e + s - 1).min(q.len())].iter().rev().map(|c| match c { b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', _ => b'N' }).collect();
            o.write_all(&r).unwrap(); o.write_all(b"\n").unwrap();
        }
    };
    let (mut name, mut q) = (String::new(), Vec::<u8>::new());
    let mut r = BufReader::with_capacity(1 << 22, File::open(&a[1]).expect("genome")); let mut line = Vec::new();
    loop {
        line.clear(); let n = r.read_until(b'\n', &mut line).unwrap();
        while line.last().map_or(false, |c| c.is_ascii_whitespace()) { line.pop(); }
        if n == 0 || line.first() == Some(&b'>') {
            if !name.is_empty() { work(&name, &q); }
            if n == 0 { break; }
            name = String::from_utf8_lossy(&line[1..]).split_whitespace().next().unwrap().to_string(); q.clear();
        } else { q.extend(line.iter().map(|c| c.to_ascii_uppercase())); }
    }
    for o in out.iter_mut() { o.flush().unwrap(); }
    assert!(seen == part.len(), "the partition names sequences that are not in the genome");
    for (n, b) in names.iter().zip(&bases) { println!("{n}\t{b}"); }
    println!("PIECES_DONE");
}
