#!/usr/bin/env python3
"""Deterministic real BAM fixtures, generated with samtools (no fake pileup)."""

import argparse
import pathlib
import random
import subprocess


def run(*args):
    subprocess.run(args, check=True)


def make(outdir: pathlib.Path, depth: int = 200, alt_reads: int = 12,
         include_edges: bool = True, second_alt_reads: int = 0,
         alt_one_strand: bool = False, error_rate: float = 0.0,
         context: str = "ordinary", base_quality: int = 40):
    outdir.mkdir(parents=True, exist_ok=True)
    reference = ("ACGT" * 50) + ("A" * 30) + ("CGTA" * 50)
    fasta = outdir / "ref.fa"
    fasta.write_text(">virus\n" + reference + "\n")
    run("samtools", "faidx", str(fasta))
    sam = outdir / "reads.sam"
    if alt_reads + second_alt_reads > depth:
        raise ValueError("alternate reads exceed depth")
    if context not in {"ordinary", "homopolymer"}:
        raise ValueError("invalid context")
    if not 0 <= base_quality <= 60:
        raise ValueError("base quality outside supported fixture range")
    rng = random.Random(773)
    start = 20 if context == "ordinary" else 180
    truth_pos0 = start + 30
    ref_base = reference[truth_pos0]
    alt1 = next(base for base in "TGCA" if base != ref_base)
    alt2 = next(base for base in "ACGT" if base not in {ref_base, alt1})
    with sam.open("w") as handle:
        handle.write(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:virus\tLN:{len(reference)}\n")
        # Single-end molecules, 80M CIGAR, 5% A>G at one site.
        # Alternating reverse flags test strand bookkeeping; BAM sequence is
        # stored in reference orientation per SAM's reverse-alignment rule.
        for i in range(depth):
            seq = list(reference[start:start + 80])
            if i < alt_reads:
                seq[30] = alt1
            elif i < alt_reads + second_alt_reads:
                seq[30] = alt2
            if error_rate:
                for j in range(80):
                    if rng.random() < error_rate:
                        seq[j] = rng.choice([base for base in "ACGT" if base != seq[j]])
            flag = 0 if alt_one_strand and i < alt_reads + second_alt_reads else (16 if i % 2 else 0)
            quality = chr(base_quality + 33) * 80 if not include_edges or i != depth - 1 else "*"
            handle.write(
                f"read{i:06d}\t{flag}\tvirus\t{start + 1}\t60\t80M\t*\t0\t0\t"
                f"{''.join(seq)}\t{quality}\n"
            )
        if include_edges:
            # These three alternate-supporting reads must not change the call.
            edge_seq = list(reference[20:100])
            edge_seq[30] = alt1
            for name, flag, mapq in [("duplicate", 1024, 60), ("secondary", 256, 60), ("missing_mq", 0, 255)]:
                handle.write(
                    f"{name}\t{flag}\tvirus\t21\t{mapq}\t80M\t*\t0\t0\t"
                    f"{''.join(edge_seq)}\t{'I' * 80}\n"
                )
            # An overlapping pair supporting the reference; count once.
            for read_no, start in [(99, 10), (147, 45)]:
                seq = reference[start:start + 80]
                handle.write(
                    f"overlap\t{read_no}\tvirus\t{start + 1}\t60\t80M\t=\t{46 if start == 10 else 11}\t0\t{seq}\t{'I' * 80}\n"
                )
            # A deletion/soft-clip CIGAR tests that SNV coordinates remain correct.
            start = 145
            seq = reference[start:start + 20] + reference[start + 21:start + 41]
            handle.write(f"cigar_del\t0\tvirus\t{start + 1}\t60\t20M1D20M\t*\t0\t0\t{seq}\t{'I' * 40}\n")
            seq = "TTTTT" + reference[145:180]
            handle.write(f"cigar_clip\t0\tvirus\t146\t60\t5S35M\t*\t0\t0\t{seq}\t{'I' * 40}\n")
            seq = reference[145:155] + "A" + reference[155:224]
            handle.write(f"cigar_ins\t0\tvirus\t146\t60\t10M1I69M\t*\t0\t0\t{seq}\t{'I' * 80}\n")
            seq = reference[145:225]
            handle.write(f"cigar_hard\t0\tvirus\t146\t60\t5H80=\t*\t0\t0\t{seq}\t{'I' * 80}\n")
            diff_seq = list(seq)
            diff_seq[40] = next(base for base in "ACGT" if base != diff_seq[40])
            handle.write(f"cigar_diff\t0\tvirus\t146\t60\t40=1X39=\t*\t0\t0\t{''.join(diff_seq)}\t{'I' * 80}\n")
            handle.write(f"cigar_pad\t0\tvirus\t146\t60\t10M1P70M\t*\t0\t0\t{seq}\t{'I' * 80}\n")
            seq = reference[145:155] + reference[156:226]
            handle.write(f"cigar_skip\t0\tvirus\t146\t60\t10M1N70M\t*\t0\t0\t{seq}\t{'I' * 80}\n")
    bam = outdir / "reads.bam"
    run("samtools", "sort", "-o", str(bam), str(sam))
    run("samtools", "index", str(bam))
    (outdir / "targets.bed").write_text(f"virus\t0\t{len(reference)}\n")
    (outdir / "primer-mask.bed").write_text("virus\t0\t20\n")
    (outdir / "truth.tsv").write_text(
        "contig\tpos\tref\talt\tcount\tdepth\n"
        f"virus\t{truth_pos0 + 1}\t{ref_base}\t{alt1}\t{alt_reads}\t{depth}\n"
        + (f"virus\t{truth_pos0 + 1}\t{ref_base}\t{alt2}\t{second_alt_reads}\t{depth}\n" if second_alt_reads else "")
    )
    return fasta, bam


def make_library(outdir: pathlib.Path, kind: str, alt_reads: int = 15, ref_reads: int = 300):
    """Single-end 80 bp reads over two overlapping amplicons (A 0-180, B 100-300),
    with an A>? substitution at 0-based position 140, inside the overlap.

    Reads that only amplicon A can explain start at 61-85; reads only B can
    explain start at 111-140; reference reads use both ranges. `kind` sets where
    the alternate reads come from: "clean" (same distribution as reference),
    "edge" (the site lies 0-3 bases from the read start), "duplicate" (one
    shared start), "one_amplicon" (only amplicon A reads).
    """
    outdir.mkdir(parents=True, exist_ok=True)
    rng = random.Random(41)
    reference = "".join(rng.choice("ACGT") for _ in range(320))
    fasta = outdir / "ref.fa"
    fasta.write_text(">virus\n" + reference + "\n")
    run("samtools", "faidx", str(fasta))
    site = 140
    alt = next(base for base in "TGCA" if base != reference[site])
    a_starts, b_starts = range(61, 86), range(111, 141)
    sam = outdir / "reads.sam"
    with sam.open("w") as handle:
        handle.write(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:virus\tLN:{len(reference)}\n")
        reads = []
        for i in range(ref_reads):
            start = rng.choice(a_starts if i % 2 else b_starts)
            reads.append((f"ref{i:04d}", start, None))
        for i in range(alt_reads):
            if kind == "edge":
                start = site - rng.choice([0, 1, 2, 3])
            elif kind == "duplicate":
                start = 120
            elif kind == "one_amplicon":
                start = rng.choice(a_starts)
            else:
                start = rng.choice(a_starts if i % 2 else b_starts)
            reads.append((f"alt{i:04d}", start, alt))
        for n, (name, start, base) in enumerate(sorted(reads, key=lambda r: r[1])):
            seq = list(reference[start:start + 80])
            if base:
                seq[site - start] = base
            flag = 16 if n % 2 else 0
            handle.write(f"{name}\t{flag}\tvirus\t{start + 1}\t60\t80M\t*\t0\t0\t{''.join(seq)}\t{'I' * 80}\n")
    bam = outdir / "reads.bam"
    run("samtools", "sort", "-o", str(bam), str(sam))
    run("samtools", "index", str(bam))
    (outdir / "amplicons.bed").write_text("virus\t0\t180\tA\nvirus\t100\t300\tB\n")
    (outdir / "single.bed").write_text("virus\t0\t320\tonly\n")
    return fasta, bam, site + 1, alt


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("outdir", type=pathlib.Path)
    parser.add_argument("--depth", type=int, default=200)
    parser.add_argument("--alt-reads", type=int, default=12)
    parser.add_argument("--parity", action="store_true", help="omit overlap, missing quality, and CIGAR edge records")
    parser.add_argument("--second-alt-reads", type=int, default=0)
    parser.add_argument("--alt-one-strand", action="store_true")
    parser.add_argument("--error-rate", type=float, default=0.0)
    parser.add_argument("--context", choices=["ordinary", "homopolymer"], default="ordinary")
    parser.add_argument("--base-quality", type=int, default=40)
    args = parser.parse_args()
    make(args.outdir, args.depth, args.alt_reads, not args.parity,
         args.second_alt_reads, args.alt_one_strand,
         args.error_rate, args.context, args.base_quality)
