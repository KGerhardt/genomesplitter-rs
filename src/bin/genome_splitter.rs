//! Write a genome's chunks as files, as TIR-Learner's genomeSplitter does.
//!   genome_splitter --genome G --output_directory D [--chunk_size N] [--overlap_size N]
//!                   [--min_size N] [--threads N] [--plan]
//! Defaults are TIR-Learner's: chunk 5,000,000, overlap 5,000, min size 5,500. --plan prints the
//! plan (chunk name, sequences, start, end) without writing.

use genome_splitter::{chunks, plan, scan, write_chunk, Params, Planned};
use rayon::prelude::*;
use std::path::PathBuf;

fn main() {
    let mut genome = None;
    let mut out = None;
    let mut p = Params::tir_learner(5_000);
    let mut threads = 1usize;
    let mut plan_only = false;
    let mut args = std::env::args().skip(1);
    let num = |v: Option<String>, flag: &str| -> u64 {
        v.and_then(|s| s.replace('_', "").parse().ok()).unwrap_or_else(|| die(&format!("{flag} needs a number")))
    };
    while let Some(a) = args.next() {
        match a.as_str() {
            "--genome" => genome = args.next().map(PathBuf::from),
            "--output_directory" => out = args.next().map(PathBuf::from),
            "--chunk_size" => p.chunk = num(args.next(), &a),
            "--overlap_size" => p.overlap = num(args.next(), &a),
            "--min_size" => {
                let m = num(args.next(), &a);
                p.min_len = (m > 0).then_some(m);
            }
            "--threads" | "--processors" => threads = num(args.next(), &a).max(1) as usize,
            "--plan" => plan_only = true,
            "-h" | "--help" => {
                eprintln!("genome_splitter --genome G --output_directory D [--chunk_size 5000000] [--overlap_size 5000] [--min_size 5500 (0: keep all)] [--threads 1] [--plan]");
                return;
            }
            _ => die(&format!("unknown argument {a}")),
        }
    }
    let genome = genome.unwrap_or_else(|| die("--genome is required"));
    if plan_only {
        let seqs = scan(&genome).unwrap_or_else(|e| die(&e.to_string()));
        for c in plan(&seqs, &p).unwrap_or_else(|e| die(&e.to_string())) {
            match &c {
                Planned::Long { seq, start, end } => println!("{}\t{seq}\t{start}\t{end}", c.name()),
                Planned::Short { seqs, .. } => println!("{}\t{}\t0\t-", c.name(), seqs.join(",")),
            }
        }
        return;
    }
    let out = out.unwrap_or_else(|| die("--output_directory is required"));
    std::fs::create_dir_all(&out).unwrap_or_else(|e| die(&e.to_string()));
    rayon::ThreadPoolBuilder::new().num_threads(threads).build_global().ok();
    let it = chunks(&genome, &p).unwrap_or_else(|e| die(&e.to_string()));
    let n = it
        .par_bridge()
        .map(|c| {
            let c = c.unwrap_or_else(|e| die(&e.to_string()));
            write_chunk(&c, &out).unwrap_or_else(|e| die(&e.to_string()));
        })
        .count();
    eprintln!("{n} chunks written to {}", out.display());
}

fn die(msg: &str) -> ! {
    eprintln!("genome_splitter: {msg}");
    std::process::exit(1)
}
