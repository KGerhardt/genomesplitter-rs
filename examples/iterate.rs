//! Time chunks() alone: read the genome and emit every chunk to memory, write nothing.
//!   cargo run --release --example iterate -- genome.fa
use genome_splitter::{chunks, Params};
fn main() {
    let path = std::env::args().nth(1).expect("genome path");
    let t = std::time::Instant::now();
    let (mut n, mut bp) = (0usize, 0usize);
    for c in chunks(path.as_ref(), &Params::tir_learner(5_000)).unwrap() {
        let c = c.unwrap();
        n += 1;
        bp += c.pieces.iter().map(|p| p.seq().len()).sum::<usize>();
    }
    eprintln!("{n} chunks, {bp} bp, {:.2} s", t.elapsed().as_secs_f64());
}
