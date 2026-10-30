"""Deterministic real BAM fixtures, generated with samtools (no fake pileup)."""

import pathlib
import subprocess


def run(*args):
    subprocess.run(args, check=True)


def finish(outdir, contig, reference, records):
    """Write ref.fa and a sorted, indexed reads.bam from SAM record lines."""
    fasta = outdir / "ref.fa"
    fasta.write_text(f">{contig}\n{reference}\n")
    run("samtools", "faidx", str(fasta))
    sam = outdir / "reads.sam"
    sam.write_text(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:{contig}\tLN:{len(reference)}\n"
                   + "".join(sorted(records, key=lambda r: (int(r.split("\t")[3]), r.split("\t")[0]))))
    bam = outdir / "reads.bam"
    run("samtools", "sort", "-o", str(bam), str(sam))
    run("samtools", "index", str(bam))
    return fasta, bam


def make(outdir: pathlib.Path, depth: int = 200, alt_reads: int = 12,
         include_edges: bool = True, second_alt_reads: int = 0,
         alt_one_strand: bool = False):
    """200 single-end 80M reads with an alt allele at virus:51 (and an optional
    second alt); edge reads (missing quality, duplicates, overlap, odd CIGARs)
    exercise the read filters. The last read has no base qualities."""
    outdir.mkdir(parents=True, exist_ok=True)
    reference = ("ACGT" * 50) + ("A" * 30) + ("CGTA" * 50)
    ref_base = reference[50]
    alt1 = next(base for base in "TGCA" if base != ref_base)
    alt2 = next(base for base in "ACGT" if base not in {ref_base, alt1})
    records = []
    for i in range(depth):
        seq = list(reference[20:100])
        if i < alt_reads:
            seq[30] = alt1
        elif i < alt_reads + second_alt_reads:
            seq[30] = alt2
        flag = 0 if alt_one_strand and i < alt_reads + second_alt_reads else (16 if i % 2 else 0)
        quality = "*" if include_edges and i == depth - 1 else "I" * 80
        records.append(f"read{i:06d}\t{flag}\tvirus\t21\t60\t80M\t*\t0\t0\t{''.join(seq)}\t{quality}\n")
    if include_edges:
        # These three alternate-supporting reads must not change the call.
        edge_seq = list(reference[20:100])
        edge_seq[30] = alt1
        for name, flag, mapq in [("duplicate", 1024, 60), ("secondary", 256, 60), ("missing_mq", 0, 255)]:
            records.append(f"{name}\t{flag}\tvirus\t21\t{mapq}\t80M\t*\t0\t0\t{''.join(edge_seq)}\t{'I' * 80}\n")
        # An overlapping pair supporting the reference; counted once.
        for flag, start, mate in [(99, 10, 46), (147, 45, 11)]:
            records.append(f"overlap\t{flag}\tvirus\t{start + 1}\t60\t80M\t=\t{mate}\t0\t"
                           f"{reference[start:start + 80]}\t{'I' * 80}\n")
        # Reads whose CIGARs must leave SNV coordinates intact.
        seq = reference[145:165] + reference[166:186]
        records.append(f"cigar_del\t0\tvirus\t146\t60\t20M1D20M\t*\t0\t0\t{seq}\t{'I' * 40}\n")
        records.append(f"cigar_clip\t0\tvirus\t146\t60\t5S35M\t*\t0\t0\tTTTTT{reference[145:180]}\t{'I' * 40}\n")
        seq = reference[145:155] + "A" + reference[155:224]
        records.append(f"cigar_ins\t0\tvirus\t146\t60\t10M1I69M\t*\t0\t0\t{seq}\t{'I' * 80}\n")
        seq = reference[145:225]
        records.append(f"cigar_hard\t0\tvirus\t146\t60\t5H80=\t*\t0\t0\t{seq}\t{'I' * 80}\n")
        diff = seq[:40] + next(b for b in "ACGT" if b != seq[40]) + seq[41:]
        records.append(f"cigar_diff\t0\tvirus\t146\t60\t40=1X39=\t*\t0\t0\t{diff}\t{'I' * 80}\n")
        records.append(f"cigar_pad\t0\tvirus\t146\t60\t10M1P70M\t*\t0\t0\t{seq}\t{'I' * 80}\n")
        seq = reference[145:155] + reference[156:226]
        records.append(f"cigar_skip\t0\tvirus\t146\t60\t10M1N70M\t*\t0\t0\t{seq}\t{'I' * 80}\n")
    fasta, bam = finish(outdir, "virus", reference, records)
    (outdir / "targets.bed").write_text(f"virus\t0\t{len(reference)}\n")
    (outdir / "primer-mask.bed").write_text("virus\t0\t20\n")
    return fasta, bam


def make_indels(outdir: pathlib.Path):
    """Four indel contexts, with Q40 BI/BD/ai/ad tags.

    Each ~40 bp window has 12 reference and 8 alternate reads: an insertion, a
    two-allele insertion site, a deletion, and an insertion beside an A run (to
    be left-normalised).
    """
    outdir.mkdir(parents=True, exist_ok=True)
    reference = list("CGTACGTTGCACTGACGATC" * 8)
    reference[132:146] = "A" * 14
    reference = "".join(reference)
    records = []

    def add_group(label, start, end, alts):
        for i, (kind, pos, payload) in enumerate([(None, 0, "")] * 12 + alts):
            seq = reference[start:end]
            cigar, offset = f"{len(seq)}M", pos - start
            if kind == "ins":
                seq = seq[:offset] + payload + seq[offset:]
                cigar = f"{offset}M{len(payload)}I{end - pos}M"
            elif kind == "del":
                seq = seq[:offset] + seq[offset + 1:]
                cigar = f"{offset}M1D{end - pos - 1}M"
            quality = "I" * len(seq)
            extra = "".join(f"\t{t}:Z:{quality}" for t in ("BI", "BD", "ai", "ad"))
            records.append(f"{label}_{i:02d}\t0\tctg\t{start + 1}\t60\t{cigar}\t*\t0\t0\t{seq}\t{quality}{extra}\n")

    add_group("insert", 0, 40, [("ins", 20, "C")] * 8)
    add_group("multi", 42, 82, [("ins", 62, "C")] * 4 + [("ins", 62, "G")] * 4)
    add_group("delete", 84, 124, [("del", 104, "")] * 8)
    add_group("homopolymer", 126, len(reference), [("ins", 137, "A")] * 8)
    fasta, bam = finish(outdir, "ctg", reference, records)
    return fasta, bam, reference
