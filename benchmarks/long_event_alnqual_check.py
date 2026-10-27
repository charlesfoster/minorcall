#!/usr/bin/env python3
"""Check ai/ad quality for long deletions before trusting --max-aligned-event.

Simulates reads from a haplotype with a known deletion and scores them with
`minorcall alnqual --max-aligned-event N`. For each deletion length it reports
the distribution of the Phred quality `ad` assigns at the event anchor:

  true      CIGAR places the gap where the read was simulated (should be high)
  shifted   same read, gap placed a few bases away, so the flank bases mismatch
            (should be low; this is the false-alignment control)
  repeat    deletion of whole repeat units placed at equivalent positions
            (should stay high: the model sums over equivalent placements)

Usage: long_event_alnqual_check.py path/to/minorcall [--limit 50] [--reads 200]
"""
import argparse
import pathlib
import random
import statistics
import subprocess
import tempfile

BASES = "ACGT"
UNIT = "CAGTCA"
REPEAT_AT, COPIES = 1000, 10


def make_reference(rng):
    ref = [rng.choice(BASES) for _ in range(2000)]
    ref[REPEAT_AT:REPEAT_AT + len(UNIT) * COPIES] = UNIT * COPIES
    return "".join(ref)


def mutate(seq, rng, rate):
    return "".join(rng.choice(BASES.replace(b, "")) if rng.random() < rate else b
                   for b in seq)


def sam_record(name, start, cigar, seq, quality):
    q = chr(33 + quality) * len(seq)
    return f"{name}\t0\tctg\t{start + 1}\t60\t{cigar}\t*\t0\t0\t{seq}\t{q}\n"


def simulate(reference, rng, reads, error, quality):
    """Yield (group, length, record)."""
    for length in (8, 16, 17, 20, 30, 40, 50):
        for i in range(reads):
            anchor = rng.randrange(200, 800)             # last base before the gap
            left = rng.randrange(30, 60)
            right = rng.randrange(30, 60)
            start = anchor - left + 1
            true_seq = reference[start:anchor + 1] + reference[anchor + 1 + length:
                                                              anchor + 1 + length + right]
            seq = mutate(true_seq, rng, error)
            yield "true", length, sam_record(
                f"true_{length}_{i}", start, f"{left}M{length}D{right}M", seq, quality), left - 1
            for shift in (2, 5):
                yield f"shifted{shift}", length, sam_record(
                    f"shifted{shift}_{length}_{i}", start,
                    f"{left + shift}M{length}D{right - shift}M", seq, quality), left + shift - 1
    # Deletion of whole repeat units, placed at each equivalent position.
    span = len(UNIT) * COPIES
    for units in (1, 3):
        length = len(UNIT) * units
        for place in (0, 2, COPIES - units):
            for i in range(reads):
                anchor = REPEAT_AT + place * len(UNIT) - 1
                # Unique sequence must follow the repeat, or a read that merely
                # ends inside it matches with no deletion at all.
                left = 40
                right = REPEAT_AT + span - (anchor + 1 + length) + 40
                start = anchor - left + 1
                true_seq = reference[start:anchor + 1] + reference[anchor + 1 + length:
                                                                  anchor + 1 + length + right]
                seq = mutate(true_seq, rng, error)
                yield f"repeat_unit{place}", length, sam_record(
                    f"repeat{place}_{length}_{i}", start, f"{left}M{length}D{right}M",
                    seq, quality), left - 1


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("binary")
    parser.add_argument("--limit", type=int, default=50)
    parser.add_argument("--reads", type=int, default=200)
    parser.add_argument("--error", type=float, default=0.01)
    parser.add_argument("--quality", type=int, default=30)
    parser.add_argument("--seed", type=int, default=7)
    args = parser.parse_args()
    rng = random.Random(args.seed)
    reference = make_reference(rng)
    with tempfile.TemporaryDirectory() as name:
        work = pathlib.Path(name)
        (work / "ref.fa").write_text(f">ctg\n{reference}\n")
        rows = list(simulate(reference, rng, args.reads, args.error, args.quality))
        sam = work / "reads.sam"
        sam.write_text(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctg\tLN:{len(reference)}\n"
                       + "".join(r[2] for r in rows))
        anchors = {r[2].split("\t")[0]: r[3] for r in rows}
        groups = {r[2].split("\t")[0]: (r[0], r[1]) for r in rows}
        bam = work / "reads.bam"
        subprocess.run(["samtools", "sort", "-o", str(bam), str(sam)], check=True)
        subprocess.run(["samtools", "index", str(bam)], check=True)
        out = work / "scored.bam"
        subprocess.run([args.binary, "alnqual", "--reference", str(work / "ref.fa"),
                        "--bam", str(bam), "--output", str(out), "--no-base-alignment",
                        "--max-aligned-event", str(args.limit), "-q"], check=True)
        view = subprocess.check_output(["samtools", "view", str(out)], text=True)
    result = {}
    for line in view.splitlines():
        f = line.split("\t")
        tags = {t[:2]: t[5:] for t in f[11:]}
        group, length = groups[f[0]]
        q = ord(tags["ad"][anchors[f[0]]]) - 33 if "ad" in tags else None
        result.setdefault((group, length), []).append(q)
    print(f"limit={args.limit} reads/cell={args.reads} base-error={args.error} baseQ={args.quality}")
    print(f"{'group':<15}{'del':>4}  {'scored':>6}  {'median Q':>8}  {'Q>=20':>6}  {'Q=0':>5}")
    for (group, length), qs in sorted(result.items(), key=lambda x: (x[0][0], x[0][1])):
        scored = [q for q in qs if q is not None]
        if not scored:
            print(f"{group:<15}{length:>4}  {0:>6}")
            continue
        print(f"{group:<15}{length:>4}  {len(scored):>6}  {statistics.median(scored):>8.0f}  "
              f"{sum(q >= 20 for q in scored) / len(scored):>6.0%}  "
              f"{sum(q == 0 for q in scored) / len(scored):>5.0%}")


if __name__ == "__main__":
    main()
