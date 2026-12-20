//! The chunks streamed by `chunks()` are exactly `plan()`'s, with the right sequence in each piece.

use genome_splitter::{chunks, plan, scan, Params, Planned};
use std::io::Write;

fn lcg(state: &mut u64) -> u64 {
    *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    *state >> 33
}

#[test]
fn stream_equals_plan() {
    let dir = std::env::temp_dir().join(format!("gs_test_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let mut st = 42u64;
    for round in 0..30 {
        let chunk = 200 + lcg(&mut st) % 5_000;
        let p = Params { chunk, overlap: lcg(&mut st) % chunk, min_len: [None, Some(1 + lcg(&mut st) % chunk)][round % 2] };
        let path = dir.join("g.fa");
        let mut f = std::fs::File::create(&path).unwrap();
        let mut truth = Vec::new();
        let n = 1 + lcg(&mut st) % 25;
        for i in 0..n {
            let len = 1 + (lcg(&mut st) % (4 * chunk)) as usize;
            let seq: Vec<u8> = (0..len).map(|_| b"ACGTacgtN"[(lcg(&mut st) % 9) as usize]).collect();
            writeln!(f, ">q{i} description").unwrap();
            for line in seq.chunks(61) {
                f.write_all(line).unwrap();
                f.write_all(b"\n").unwrap();
            }
            truth.push((format!("q{i}"), seq.to_ascii_uppercase()));
        }
        drop(f);
        let mut want = plan(&scan(&path).unwrap(), &p).unwrap();
        let got: Vec<_> = chunks(&path, &p).unwrap().map(|c| c.unwrap()).collect();
        for c in &got {
            for piece in &c.pieces {
                let full = &truth.iter().find(|(n, _)| *n == piece.name).unwrap().1;
                let s = piece.offset as usize;
                assert_eq!(piece.seq(), &full[s..s + piece.seq().len()]);
                if let Planned::Long { end, .. } = c.plan {
                    assert_eq!(s + piece.seq().len(), end as usize);
                } else {
                    assert_eq!(piece.seq().len(), full.len());
                }
            }
        }
        let mut got: Vec<_> = got.into_iter().map(|c| c.plan).collect();
        let key = |x: &Planned| x.name();
        want.sort_by_key(key);
        got.sort_by_key(key);
        assert_eq!(got, want, "round {round}");
    }
    std::fs::remove_dir_all(&dir).ok();
}
