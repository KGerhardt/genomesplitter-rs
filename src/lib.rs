//! TIR-Learner's genomeSplitter (TIR-Learner4/app/genomeSplitter.py) in Rust.
//!
//! The same chunk plan as the Python, emitted to memory ([`chunks`]) or written as the same files
//! ([`write_chunk`]). TIR-Learner resolves overlaps per chunk, so the plan must match exactly:
//!
//! * Sequences shorter than `min_len` are dropped (Python: `slen >= minimum_seq_size` is kept).
//! * A sequence longer than `chunk` is "long": it is cut into the fewest pieces of near-equal size
//!   whose length including `overlap` does not exceed `chunk` (`evenly_chunk_long_sequences`).
//!   Each piece is its own chunk, `long_chunk_{name}_offset_{start}`, record `{name};;{start}`.
//! * The others are "short" and are grouped (`aggregate_small_sequences`): ordered by length,
//!   longest first (ties in file order), each is added to the group with the least sequence so far
//!   (ties to the lowest group). The number of groups is `round(total / chunk + 0.5)`, Python's
//!   round (half to even). Chunk `short_chunk_{group}_offset_0`, records `{name};;0`.
//! * Sequence names are the header up to the first whitespace; sequences are uppercased.
//!
//! The arithmetic follows the Python, floating-point divisions included, so the plan is identical.

use std::collections::{HashSet, VecDeque};
use std::fmt;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// Chunk sizes, as genomeSplitter takes them. TIR-Learner v4.10: chunk 5,000,000, overlap = max TIR
/// length (5,000), min_len = max TIR length + 500 (5,500).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Params {
    pub chunk: u64,
    pub overlap: u64,
    /// Drop sequences shorter than this (None keeps all, as genomeSplitter's own CLI does).
    pub min_len: Option<u64>,
}

impl Params {
    pub fn tir_learner(max_tir_len: u64) -> Self {
        Params { chunk: 5_000_000, overlap: max_tir_len, min_len: Some(max_tir_len + 500) }
    }

    /// genomeSplitter's checks: chunk > 0 and overlap < chunk.
    pub fn validate(&self) -> Result<(), Error> {
        if self.chunk == 0 {
            return Err(Error::Params("chunk size must be positive".into()));
        }
        if self.overlap >= self.chunk {
            return Err(Error::Params("overlap must be smaller than chunk size".into()));
        }
        Ok(())
    }
}

#[derive(Debug)]
pub enum Error {
    Params(String),
    Read(String),
    DuplicateName(String),
    Io(std::io::Error),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        match self {
            Error::Params(s) => write!(f, "bad parameters: {s}"),
            Error::Read(s) => write!(f, "reading FASTA: {s}"),
            Error::DuplicateName(s) => write!(f, "sequence name {s:?} occurs more than once"),
            Error::Io(e) => write!(f, "{e}"),
        }
    }
}

impl std::error::Error for Error {}

impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Self {
        Error::Io(e)
    }
}

/// Sequence name from a FASTA header: up to the first whitespace, as pyfastx names it.
pub fn header_name(id: &[u8]) -> &[u8] {
    let end = id.iter().position(|b| b.is_ascii_whitespace()).unwrap_or(id.len());
    &id[..end]
}

/// `evenly_chunk_long_sequences` for one sequence of `len > chunk`: 0-based half-open (start, end).
pub fn long_intervals(len: u64, chunk: u64, overlap: u64) -> Vec<(u64, u64)> {
    // Python: n = len // chunk; adjusted = len + (n - 1) * overlap;
    // while int(adjusted / n) > chunk: n += 1 ... ; size = int(len / n) + overlap
    // (true division then truncation: same IEEE doubles here for lengths below 2^53)
    let mut n = len / chunk;
    if n == 0 {
        // len <= chunk is never long in genomeSplitter (Python would divide by zero); one piece
        return vec![(0, len)];
    }
    let adjusted = |n: u64| len + (n - 1) * overlap;
    while (adjusted(n) as f64 / n as f64) as u64 > chunk {
        n += 1;
    }
    let size = (len as f64 / n as f64) as u64 + overlap;
    let (mut start, mut end) = (0u64, 0u64);
    let mut out = Vec::new();
    while end < len {
        end = (start + size).min(len);
        out.push((start, end));
        start = end - overlap;
    }
    out
}

/// `aggregate_small_sequences`: `lengths` in file order; returns (group id, member indices into
/// `lengths`, in the order they were added), empty groups removed.
pub fn short_groups(lengths: &[u64], chunk: u64) -> Vec<(usize, Vec<usize>)> {
    if lengths.is_empty() {
        return Vec::new();
    }
    let total: u64 = lengths.iter().sum();
    // Python: int(round((total / chunk) + 0.5, 0)); round() is half to even
    let n = ((total as f64 / chunk as f64) + 0.5).round_ties_even() as usize;
    // (n is 0 only if total / chunk < ~1e-16, where the Python fails; use one group)
    let n = n.max(1);
    let mut order: Vec<usize> = (0..lengths.len()).collect();
    order.sort_by(|&a, &b| lengths[b].cmp(&lengths[a])); // stable: ties stay in file order
    let mut groups: Vec<Vec<usize>> = vec![Vec::new(); n];
    let mut filled = vec![0u64; n];
    let mut shortest = 0usize;
    for i in order {
        groups[shortest].push(i);
        filled[shortest] += lengths[i];
        // min(dict, key=get): first group with the least sequence
        shortest = (0..n).min_by_key(|&g| (filled[g], g)).unwrap();
    }
    groups.into_iter().enumerate().filter(|(_, m)| !m.is_empty()).collect()
}

/// One planned chunk, without sequence.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Planned {
    /// One piece of a long sequence.
    Long { seq: String, start: u64, end: u64 },
    /// A group of whole short sequences, in the order the Python writes them.
    Short { group: usize, seqs: Vec<String> },
}

impl Planned {
    /// File stem genomeSplitter gives this chunk.
    pub fn name(&self) -> String {
        match self {
            Planned::Long { seq, start, .. } => format!("long_chunk_{seq}_offset_{start}"),
            Planned::Short { group, .. } => format!("short_chunk_{group}_offset_0"),
        }
    }
}

/// genomeSplitter's plan for sequences (name, length) in file order: long chunks by sequence, then
/// short groups by group id (`overall_split_plan`'s order).
pub fn plan(seqs: &[(String, u64)], p: &Params) -> Result<Vec<Planned>, Error> {
    p.validate()?;
    let mut seen = HashSet::new();
    for (name, _) in seqs {
        if !seen.insert(name.as_str()) {
            return Err(Error::DuplicateName(name.clone()));
        }
    }
    let kept: Vec<&(String, u64)> = seqs.iter().filter(|(_, l)| p.min_len.is_none_or(|m| *l >= m)).collect();
    let mut out = Vec::new();
    for (name, len) in kept.iter().filter(|(_, l)| *l > p.chunk) {
        for (start, end) in long_intervals(*len, p.chunk, p.overlap) {
            out.push(Planned::Long { seq: name.clone(), start, end });
        }
    }
    let shorts: Vec<&(String, u64)> = kept.into_iter().filter(|(_, l)| *l <= p.chunk).collect();
    let lens: Vec<u64> = shorts.iter().map(|(_, l)| *l).collect();
    for (group, members) in short_groups(&lens, p.chunk) {
        out.push(Planned::Short { group, seqs: members.iter().map(|&i| shorts[i].0.clone()).collect() });
    }
    Ok(out)
}

/// Names and lengths of every sequence, in file order (one pass with needletail).
pub fn scan(path: &Path) -> Result<Vec<(String, u64)>, Error> {
    let mut r = needletail::parse_fastx_file(path).map_err(|e| Error::Read(e.to_string()))?;
    let mut out = Vec::new();
    while let Some(rec) = r.next() {
        let rec = rec.map_err(|e| Error::Read(e.to_string()))?;
        out.push((String::from_utf8_lossy(header_name(rec.id())).into_owned(), rec.num_bases() as u64));
    }
    Ok(out)
}

/// One sequence of a chunk: `seq()` is `{name}[offset ..]`, uppercased. Pieces of one long
/// sequence share its buffer, which is freed when the last piece is dropped.
#[derive(Debug, Clone)]
pub struct Piece {
    pub name: String,
    pub offset: u64,
    buf: Arc<Vec<u8>>,
    range: Range<usize>,
}

impl Piece {
    /// A piece holding its own sequence, for callers that already have it in memory (the in-memory
    /// detector APIs and the Python bindings). The sequence is uppercased, as [`chunks`] does.
    pub fn in_memory(name: impl Into<String>, offset: u64, seq: &[u8]) -> Self {
        let buf: Vec<u8> = seq.iter().map(|b| b.to_ascii_uppercase()).collect();
        let range = 0..buf.len();
        Piece { name: name.into(), offset, buf: Arc::new(buf), range }
    }

    pub fn seq(&self) -> &[u8] {
        &self.buf[self.range.clone()]
    }
    /// The record id TIR-Learner uses: `{name};;{offset}`.
    pub fn id(&self) -> String {
        format!("{};;{}", self.name, self.offset)
    }
}

/// One chunk: a piece of a long sequence, or a group of whole short sequences.
#[derive(Debug, Clone)]
pub struct Chunk {
    pub plan: Planned,
    pub pieces: Vec<Piece>,
}

impl Chunk {
    pub fn name(&self) -> String {
        self.plan.name()
    }

    /// A chunk of sequences already in memory, planned as one short group (as a chunk of whole
    /// sequences is). `chunks` is still the way to read a genome; this is for callers handed
    /// sequence directly.
    pub fn in_memory<N: Into<String>, S: AsRef<[u8]>>(seqs: impl IntoIterator<Item = (N, S)>) -> Self {
        let pieces: Vec<Piece> = seqs.into_iter().map(|(n, s)| Piece::in_memory(n, 0, s.as_ref())).collect();
        let plan = Planned::Short { group: 0, seqs: pieces.iter().map(|p| p.name.clone()).collect() };
        Chunk { plan, pieces }
    }
}

/// Chunks of the genome at `path`, in one pass over it. Long chunks are emitted as their sequence
/// is read; short sequences are held until the end of the file, when their grouping is known, and
/// then emitted by group. Memory: the longest long sequence still in use plus all short sequences.
/// The chunks are those of [`plan`]; only the order differs (long chunks in file order, then the
/// short groups).
pub fn chunks(path: &Path, p: &Params) -> Result<Chunks, Error> {
    p.validate()?;
    let reader = needletail::parse_fastx_file(path).map_err(|e| Error::Read(e.to_string()))?;
    Ok(Chunks { reader: Some(reader), p: *p, ready: VecDeque::new(), shorts: Vec::new(), seen: HashSet::new() })
}

pub struct Chunks {
    reader: Option<Box<dyn needletail::FastxReader>>,
    p: Params,
    ready: VecDeque<Chunk>,
    shorts: Vec<(String, Arc<Vec<u8>>)>,
    seen: HashSet<String>,
}

impl Chunks {
    fn read_one(&mut self) -> Result<bool, Error> {
        let Some(reader) = self.reader.as_mut() else { return Ok(false) };
        let Some(rec) = reader.next() else {
            self.reader = None;
            self.finish_shorts();
            return Ok(true);
        };
        let rec = rec.map_err(|e| Error::Read(e.to_string()))?;
        let name = String::from_utf8_lossy(header_name(rec.id())).into_owned();
        if !self.seen.insert(name.clone()) {
            return Err(Error::DuplicateName(name));
        }
        let len = rec.num_bases() as u64;
        if self.p.min_len.is_some_and(|m| len < m) {
            return Ok(true);
        }
        let mut seq = rec.seq().into_owned();
        seq.make_ascii_uppercase();
        let buf = Arc::new(seq);
        if len > self.p.chunk {
            for (start, end) in long_intervals(len, self.p.chunk, self.p.overlap) {
                let piece = Piece { name: name.clone(), offset: start, buf: buf.clone(), range: start as usize..end as usize };
                self.ready.push_back(Chunk { plan: Planned::Long { seq: name.clone(), start, end }, pieces: vec![piece] });
            }
        } else {
            self.shorts.push((name, buf));
        }
        Ok(true)
    }

    fn finish_shorts(&mut self) {
        let shorts = std::mem::take(&mut self.shorts);
        let lens: Vec<u64> = shorts.iter().map(|(_, b)| b.len() as u64).collect();
        for (group, members) in short_groups(&lens, self.p.chunk) {
            let pieces: Vec<Piece> = members
                .iter()
                .map(|&i| {
                    let (name, buf) = &shorts[i];
                    Piece { name: name.clone(), offset: 0, buf: buf.clone(), range: 0..buf.len() }
                })
                .collect();
            let seqs = pieces.iter().map(|x| x.name.clone()).collect();
            self.ready.push_back(Chunk { plan: Planned::Short { group, seqs }, pieces });
        }
    }
}

impl Iterator for Chunks {
    type Item = Result<Chunk, Error>;
    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if let Some(c) = self.ready.pop_front() {
                return Some(Ok(c));
            }
            match self.read_one() {
                Ok(true) => continue,
                Ok(false) => return None,
                Err(e) => {
                    self.reader = None;
                    self.shorts.clear();
                    return Some(Err(e));
                }
            }
        }
    }
}

/// Write a chunk as genomeSplitter does: `{dir}/{name}.fasta`, `>{name};;{offset}` and the
/// sequence in lines of 70. Byte-identical to the Python output.
pub fn write_chunk(c: &Chunk, dir: &Path) -> Result<PathBuf, Error> {
    let path = dir.join(format!("{}.fasta", c.name()));
    let mut w = BufWriter::with_capacity(1 << 20, File::create(&path)?);
    for piece in &c.pieces {
        writeln!(w, ">{}", piece.id())?;
        // Python: print('\n'.join(70 bp lines)) -> an empty sequence gives one empty line
        let s = piece.seq();
        let mut lines = s.chunks(70).peekable();
        if lines.peek().is_none() {
            w.write_all(b"\n")?;
        }
        for line in lines {
            w.write_all(line)?;
            w.write_all(b"\n")?;
        }
    }
    w.flush()?;
    Ok(path)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn long_pieces_cover_and_overlap() {
        let iv = long_intervals(12_345_678, 5_000_000, 5_000);
        assert_eq!(iv.first().unwrap().0, 0);
        assert_eq!(iv.last().unwrap().1, 12_345_678);
        for w in iv.windows(2) {
            assert_eq!(w[1].0, w[0].1 - 5_000);
        }
        assert!(iv.iter().all(|(s, e)| e - s <= 5_000_000));
        // n = 2: adjusted 12,350,678 / 2 > 5 Mbp; n = 3: 4,118,559 <= 5 Mbp; size 4,115,226 + 5,000
        assert_eq!(iv, vec![(0, 4_120_226), (4_115_226, 8_235_452), (8_230_452, 12_345_678)]);
    }

    #[test]
    fn short_grouping_rounds_half_to_even() {
        // total / chunk = 2.0 -> round(2.5) = 2 groups; 1.0 -> round(1.5) = 2 groups
        assert_eq!(short_groups(&[50, 50, 50, 50], 100).len(), 2);
        assert_eq!(short_groups(&[50, 50], 100).len(), 2);
        // longest first to the emptiest group, ties to the lowest group, ties in length by file order
        let g = short_groups(&[10, 30, 30, 20, 5], 50);
        assert_eq!(g, vec![(0, vec![1, 3]), (1, vec![2, 0, 4])]);
    }

    #[test]
    fn empty_groups_dropped() {
        // total / chunk = 0.03 -> round(0.53) = 1
        assert_eq!(short_groups(&[3], 100), vec![(0, vec![0])]);
        // 2 sequences, round(1.9 + 0.5) = 2
        assert_eq!(short_groups(&[95, 95], 100).len(), 2);
    }

    #[test]
    fn names_stop_at_whitespace() {
        assert_eq!(header_name(b"chr1 desc"), b"chr1");
        assert_eq!(header_name(b"b\tTabbed"), b"b");
        assert_eq!(header_name(b"e|x;y"), b"e|x;y");
    }
}

#[cfg(test)]
mod in_memory_tests {
    use super::*;

    #[test]
    fn in_memory_pieces_carry_their_sequence() {
        let c = Chunk::in_memory([("a", b"acgt".as_ref()), ("b", b"TTnn".as_ref())]);
        assert_eq!(c.pieces.len(), 2);
        assert_eq!(c.pieces[0].seq(), b"ACGT");          // uppercased, as chunks() does
        assert_eq!(c.pieces[1].seq(), b"TTNN");
        assert_eq!(c.pieces[0].id(), "a;;0");
        assert_eq!(c.name(), "short_chunk_0_offset_0");
    }
}
