"""Compare genome_splitter with TIR-Learner's genomeSplitter.py, byte for byte, on random genomes.

    python compare_python.py <TIR-Learner4/app dir> <genome_splitter binary> <work dir> [rounds] [seed]
    python compare_python.py <app dir> <binary> <work dir> --genome G.fa --chunk N --overlap N --min N

Needs pyfastx (TIR-Learner's environment). Each round writes a random genome (lengths around and at
the chunk size, lowercase, descriptions, different line widths), picks chunk/overlap/min sizes, runs
both and compares the file names and the bytes of every file. With --genome, one comparison on a real
genome.
"""
import filecmp
import os
import random
import shutil
import subprocess
import sys


def write_genome(path, rng, chunk):
    n = rng.randint(1, 40)
    picks = [0, 1, chunk - 1, chunk, chunk + 1, 2 * chunk, 2 * chunk + 1, 3 * chunk - 7]
    width = rng.choice([50, 60, 70, 80, 1000])
    with open(path, "w") as f:
        for i in range(n):
            r = rng.random()
            if r < 0.2:
                ln = max(0, rng.choice(picks))
            elif r < 0.5:
                ln = rng.randint(chunk, 6 * chunk)
            else:
                ln = rng.randint(0, chunk)
            if i == n - 1:
                ln = max(ln, 1)  # needletail rejects an empty last record (pyfastx reads it as 0 bp)
            seq = "".join(rng.choice("ACGTacgtNNRY") for _ in range(ln))
            desc = rng.choice(["", " some description", "\tx=1"])
            f.write(f">s{i}_{rng.randint(0, 999)}{desc}\n")
            for j in range(0, len(seq), width):
                f.write(seq[j:j + width] + "\n")


def run_both(app, binary, genome, chunk, overlap, minimum, work):
    sys.path.insert(0, app)
    from genomeSplitter import genomeSplitter
    py, rs = os.path.join(work, "py"), os.path.join(work, "rs")
    for d in (py, rs):
        shutil.rmtree(d, ignore_errors=True)
    for f in (genome + ".fxi",):
        if os.path.exists(f):
            os.remove(f)
    gs = genomeSplitter(genome_file=genome, output_directory=py, chunk_size=chunk, overlap_size=overlap,
                        minimum_seq_size=minimum, procs=2, quiet=True)
    try:
        gs.run()
    except ValueError:
        # genomeSplitter fails on an empty plan (every sequence under the minimum)
        if gs.overall_split_plan:
            raise
        os.makedirs(py, exist_ok=True)
    subprocess.run([binary, "--genome", genome, "--output_directory", rs, "--chunk_size", str(chunk),
                    "--overlap_size", str(overlap), "--min_size", str(minimum or 0), "--threads", "2"],
                   check=True, stderr=subprocess.DEVNULL)
    a = sorted(f for f in os.listdir(py) if f.endswith(".fasta"))
    b = sorted(os.listdir(rs))
    if a != b:
        return f"file names differ: python {len(a)}, rust {len(b)}; only python {sorted(set(a) - set(b))[:5]}, only rust {sorted(set(b) - set(a))[:5]}"
    _, mismatch, errors = filecmp.cmpfiles(py, rs, a, shallow=False)
    if mismatch or errors:
        return f"{len(mismatch)} files differ, e.g. {mismatch[:3]}"
    return f"identical ({len(a)} files)"


def main():
    app, binary, work = sys.argv[1], os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3])
    os.makedirs(work, exist_ok=True)
    if "--genome" in sys.argv:
        a = sys.argv
        get = lambda k: int(a[a.index(k) + 1])
        print(run_both(app, binary, os.path.abspath(a[a.index("--genome") + 1]), get("--chunk"),
                       get("--overlap"), get("--min") or None, work))
        return
    rounds = int(sys.argv[4]) if len(sys.argv) > 4 else 50
    rng = random.Random(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
    bad = 0
    for k in range(rounds):
        chunk = rng.randint(100, 20_000)
        overlap = rng.randint(0, chunk - 1)
        minimum = rng.choice([None, 1, rng.randint(1, 2 * chunk)])
        genome = os.path.join(work, "g.fa")
        write_genome(genome, rng, chunk)
        res = run_both(app, binary, genome, chunk, overlap, minimum, work)
        if not res.startswith("identical"):
            bad += 1
            keep = os.path.join(work, f"fail_{k}.fa")
            shutil.copy(genome, keep)
            print(f"round {k}: chunk {chunk} overlap {overlap} min {minimum}: {res} (genome kept: {keep})")
    print(f"{rounds - bad} of {rounds} rounds identical")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
