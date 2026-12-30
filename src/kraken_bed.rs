// kraken_bed: Kraken2 output -> the format of `hks lookup --report-misses --no-header`.
//
// usage: kraken_bed KRAKEN_OUTPUT SEQUENCE_NAMES TAXIDS K OUT.bed
//   SEQUENCE_NAMES  one query name per line, in query order     TAXIDS  "taxid<tab>label" lines
// Not found (0) and ambiguous (A) k-mers become "none", as HKS reports k-mers with N.
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() != 6 { eprintln!("usage: kraken_bed KRAKEN_OUTPUT SEQUENCE_NAMES TAXIDS K OUT.bed"); std::process::exit(2); }
    let names: Vec<String> = std::fs::read_to_string(&a[2]).expect("names").lines().map(|l| l.split_whitespace().next().unwrap().to_string()).collect();
    let tax: HashMap<String, String> = std::fs::read_to_string(&a[3]).expect("taxids").lines().map(|l| { let (x, y) = l.split_once('\t').unwrap(); (x.to_string(), y.to_string()) }).collect();
    let k: u64 = a[4].parse().expect("K");
    let mut o = BufWriter::with_capacity(1 << 22, File::create(&a[5]).expect("output"));
    let mut r = BufReader::with_capacity(1 << 22, File::open(&a[1]).expect("input"));
    let (mut line, mut next, mut amb, mut all) = (String::new(), 0usize, 0u64, 0u64);
    loop {
        line.clear(); if r.read_line(&mut line).unwrap() == 0 { break; }
        assert!(line.ends_with('\n'), "input is cut short");
        let c: Vec<&str> = line.trim_end().split('\t').collect(); assert!(c.len() == 5, "expected 5 columns");
        assert!(next < names.len() && names[next] == c[1], "sequence {} is out of order", c[1]);
        let len: u64 = c[3].parse().unwrap(); let (mut p, mut s, mut cur) = (0u64, 0u64, "");
        for h in c[4].split(' ') {
            let (t, n) = h.split_once(':').expect("hit"); let n: u64 = n.parse().unwrap();
            let l = match t { "0" => "none", "A" => { amb += n; "none" } _ => tax.get(t).unwrap_or_else(|| panic!("unknown taxid {t}")).as_str() };
            if l != cur { if p > s { writeln!(o, "{next}\t{s}\t{p}\t{cur}").unwrap(); } s = p; cur = l; }
            p += n;
        }
        if p > s { writeln!(o, "{next}\t{s}\t{p}\t{cur}").unwrap(); }
        assert!(p == len + 1 - k, "{}: {p} k-mers in a sequence of {len}", c[1]); all += p; next += 1;
    }
    assert!(next == names.len(), "only {next} of {} sequences", names.len());
    o.flush().unwrap(); println!("kmers\t{all}\tambiguous\t{amb}\nKRAKEN_BED_DONE");
}
