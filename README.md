# genomesplitter-rs

TIR-Learner's genomeSplitter (`TIR-Learner4/app/genomeSplitter.py`) as a Rust library and CLI. It
produces the same chunk plan, either emitted to memory or written as byte-identical files. TIR-Learner
resolves overlaps per chunk, so a port of TIR-Learner needs exactly these chunks.

```rust
use genome_splitter::{chunks, Params};
for c in chunks(path, &Params::tir_learner(5_000))? {
    let c = c?;                       // c.name() == "long_chunk_chr1_offset_0", ...
    for piece in &c.pieces {          // piece.id() == "chr1;;0", piece.seq(): uppercased bytes
    }
}
```

`chunks` reads the genome once with needletail, so plain or compressed FASTA works. Long chunks
are emitted as soon as their sequence is read; pieces of one sequence share its buffer. Short
sequences are held until the end of the file, since their grouping needs every length. Peak memory
is the longest sequence still in use plus all short sequences: 1.6 GB on the 1.7 GB Pacific white
shrimp assembly, which is almost all short scaffolds. `plan` gives the plan from (name, length) pairs
without reading sequence.

The plan:
- Sequences under `min_len` are dropped (TIR-Learner: max TIR length + 500).
- A sequence longer than `chunk` is cut into the fewest near-equal pieces that fit, overlapping
  by `overlap`.
- The rest are grouped: longest first, each to the group with the least sequence so far.

The arithmetic follows the Python, including its float divisions and its round-half-to-even group
count.

```
genome_splitter --genome G.fa --output_directory D [--chunk_size 5000000] [--overlap_size 5000]
                [--min_size 5500] [--threads N] [--plan]
```

Defaults are TIR-Learner's. `--min_size 0` keeps everything, as genomeSplitter's own CLI does. The
CLI does not write genomeSplitter.log or .fxi indices.

## Tested against the Python

`scripts/compare_python.py` runs both on random genomes and compares file names and bytes. Each
genome has lengths at and around the chunk size, lowercase, IUPAC codes, descriptions and different
line widths. Chunk, overlap and minimum are drawn at random.

- Two seeds, 140 genomes: all identical. That covered 13,946 long chunks, 381 short chunks, and 57
  genomes with more than one short group.
- At TIR-Learner's settings (5 Mbp, 5,000, 5,500), the rice MSU7 genome (81 chunks) and the Pacific
  white shrimp (333 chunks) are identical, at 1 and 4 threads.

Differences from the Python, all on input that real assemblies don't have:
- An empty record at the very end of the file is an error. needletail rejects it; pyfastx reads it
  as 0 bp, and TIR-Learner then drops it for being under the minimum.
- On CRLF line endings or spaces inside a sequence, pyfastx's index gets lengths wrong. Here CRLF is
  read correctly.
- If every sequence is under the minimum, the result is no chunks. genomeSplitter raises an error
  instead.
- A repeated sequence name is an error.
