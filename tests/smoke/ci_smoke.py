#!/usr/bin/env python3
"""Self-contained check, no downloads (about half a minute):

    pixi run python ci_smoke.py [--minorcall PATH]

Simulates a mixture on a random 5 kb genome with ART (every variant on its own haplotype, read
fraction = allele fraction) and a variant-free control, calls with minorcall and LoFreq, scores
truth recall and edge-masked false positives, and fails if minorcall leaves its expected band.
"""
import argparse
import os
import pathlib
import random
import subprocess
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
env_bin = HERE / ".pixi" / "envs" / "default" / "bin"
if env_bin.is_dir():
    os.environ["PATH"] = f"{env_bin}{os.pathsep}{os.environ['PATH']}"

LENGTH, DEPTH, EDGE, SEED = 5000, 2000, 150, 7
LEVELS = [0.02, 0.05, 0.10]             # three variants per level: SNV, 1 bp insertion, 3 bp deletion
MIN_RECALL = 0.85                       # minorcall, default calls, of 9 truth variants
MAX_FP = 2                              # default-call errors, per dataset (mixture and control)


def sh(cmd):
    """Run a shell command and raise RuntimeError with stderr tail on failure."""
    p = subprocess.run(cmd, shell=True, check=False, capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(f"command failed ({p.returncode}): {cmd}\n{p.stderr[-800:]}")
    return p


def write_fasta(path, seqs):
    """Write a FASTA dictionary wrapped at 80 characters per line."""
    with open(path, "w") as out:
        for name, seq in seqs.items():
            out.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                out.write(seq[i:i + 80] + "\n")


def vcf_records(path):
    """Yield (chrom, pos, ref, [alt], filter) for each non-header VCF line."""
    for line in pathlib.Path(path).read_text().splitlines():
        if not line or line[0] == "#":
            continue
        f = line.split("\t")
        yield f[0], int(f[1]), f[3], f[4].split(","), f[6]


def normalise(pos, ref, alt, seq):
    """Trim shared bases, then left-align indels (VCF convention: anchored on the base before)."""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    if len(ref) != len(alt):
        while ref[-1] == alt[-1] and pos > 1:
            ref, alt, pos = seq[pos - 2] + ref[:-1], seq[pos - 2] + alt[:-1], pos - 1
        while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
            ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def allele_keys(chrom, pos, ref, alt, seqs):
    """Normalised allele keys of one record; an equal-length multi-base change gives one SNV each."""
    ref, alt = ref.upper(), alt.upper()
    if len(ref) == len(alt) > 1:
        return [(chrom, pos + i, a, b) for i, (a, b) in enumerate(zip(ref, alt)) if a != b]
    return [(chrom,) + normalise(pos, ref, alt, seqs[chrom])]


def pass_keys(vcf_path, seqs):
    """Collect normalised PASS allele keys from a VCF."""
    called = set()
    for chrom, pos, ref, alts, flt in vcf_records(vcf_path):
        if flt != "PASS":
            continue
        for alt in alts:
            if not alt or alt == "*" or alt.startswith("<"):
                continue
            called.update(allele_keys(chrom, pos, ref, alt, seqs))
    return called


def run_minorcall(binary, ref, bam, out_vcf, seqs):
    """Run minorcall call (PASS records by default) and return normalised PASS allele keys."""
    sh(f"{binary} call --reference {ref} --bam {bam} --platform illumina --threads 4 -q --output {out_vcf}")
    return pass_keys(out_vcf, seqs)


def run_lofreq(ref, bam, out_dir, seqs):
    """Run LoFreq with dindel indel qualities and return normalised PASS allele keys."""
    out_dir.mkdir(parents=True, exist_ok=True)
    prepared = out_dir / "prepared.bam"
    vcf = out_dir / "lofreq.vcf"
    sh(f"lofreq indelqual --dindel -f {ref} -o {prepared} {bam} && samtools index {prepared}")
    base = f"--call-indels -f {ref} -o {vcf} {prepared}"
    try:
        sh(f"lofreq call-parallel --pp-threads 4 {base}")
    except RuntimeError:
        sh(f"lofreq call {base}")
    return pass_keys(vcf, seqs)


def overlaps_edge(key, ref_len, edge):
    """True when the allele touches either excluded end [1..edge] or [ref_len-edge..ref_len]."""
    _, pos, ref, _ = key
    return pos <= edge or pos + len(ref) - 1 >= ref_len - edge


def score(called_keys, truth_keys, ref_len, edge):
    """Return (true_positives, truth_count, edge_masked_errors)."""
    tp = len(called_keys & truth_keys)
    errors = sum(1 for k in called_keys if k not in truth_keys and not overlaps_edge(k, ref_len, edge))
    return tp, len(truth_keys), errors


def plan(ref, rng):
    """9 variants, 250+ bp apart, away from the ends and from homopolymers."""
    variants, used = [], []
    for level in LEVELS:
        for kind in ("snv", "ins", "del"):
            while True:
                pos = rng.randrange(EDGE + 20, LENGTH - EDGE - 20)    # 0-based
                window = ref[pos - 3:pos + 8]
                if any(abs(pos - u) < 250 for u in used) or any(window[i] == window[i + 1] == window[i + 2]
                                                                for i in range(len(window) - 2)):
                    continue
                break
            used.append(pos)
            if kind == "snv":
                v = (pos, ref[pos], rng.choice([b for b in "ACGT" if b != ref[pos]]))
            elif kind == "ins":
                v = (pos, ref[pos], ref[pos] + rng.choice([b for b in "ACGT" if b not in (ref[pos], ref[pos + 1])]))
            else:
                v = (pos, ref[pos:pos + 4], ref[pos])
            variants.append((*v, level))
    return variants


def simulate(work, ref, variants, tag, seed):
    """Mix haplotypes at their allele fractions; return the aligned, sorted, indexed BAM."""
    fq1, fq2 = work / f"{tag}_1.fq", work / f"{tag}_2.fq"
    haps = [("ref", ref, 1 - sum(v[3] for v in variants))]
    for i, (pos, r, a, level) in enumerate(variants):
        haps.append((f"v{i}", ref[:pos] + a + ref[pos + len(r):], level))
    with open(fq1, "w") as o1, open(fq2, "w") as o2:
        for i, (name, seq, share) in enumerate(haps):
            fa = work / f"{tag}_{name}.fa"
            write_fasta(fa, {"smoke": seq})
            prefix = work / f"{tag}_{name}_"
            sh(f"art_illumina -ss HS25 -i {fa} -p -l 150 -f {DEPTH * share:.4f} -m 400 -s 50 "
               f"-rs {seed + i} -na -q -o {prefix} >/dev/null")
            for end, out in (("1", o1), ("2", o2)):
                fq = pathlib.Path(f"{prefix}{end}.fq")
                for n, line in enumerate(fq.read_text().splitlines()):
                    out.write((f"@{name}_{line[1:]}" if n % 4 == 0 else line) + "\n")
    bam = work / f"{tag}.bam"
    sh(f"bwa mem -t 4 -R '@RG\\tID:{tag}\\tSM:{tag}' {work / 'ref.fa'} {fq1} {fq2} 2>/dev/null | "
       f"samtools sort -o {bam} - && samtools index {bam}")
    return bam


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--minorcall", default=str(HERE.parent.parent / "target" / "release" / "minorcall"))
    p.add_argument("--seed", type=int, default=SEED, help="simulation random seed")
    a = p.parse_args()
    rng = random.Random(a.seed)
    ref = "".join(rng.choice("ACGT") for _ in range(LENGTH))
    variants = plan(ref, rng)
    failures = []
    with tempfile.TemporaryDirectory() as tmp:
        work = pathlib.Path(tmp)
        ref_fa = work / "ref.fa"
        seqs = {"smoke": ref}
        write_fasta(ref_fa, seqs)
        sh(f"bwa index {ref_fa} 2>/dev/null && samtools faidx {ref_fa}")
        truth_keys = {k for pos, r, alt, _ in variants for k in allele_keys("smoke", pos + 1, r, alt, seqs)}
        bams = {"mixture": simulate(work, ref, variants, "mixture", 100 + a.seed),
                "control": simulate(work, ref, [], "control", 200 + a.seed)}
        print(f"{'dataset':9} {'caller':10} {'truth found':>11} {'errors':>7}")
        for tag, bam in bams.items():
            truth = truth_keys if tag == "mixture" else set()
            runs = {
                "minorcall": run_minorcall(a.minorcall, ref_fa, bam, work / f"{tag}_minorcall.vcf", seqs),
                "lofreq": run_lofreq(ref_fa, bam, work / f"{tag}_lofreq", seqs),
            }
            for caller, called in runs.items():
                tp, truth_n, errors = score(called, truth, LENGTH, EDGE)
                print(f"{tag:9} {caller:10} {tp:>6}/{truth_n:<4} {errors:>7}")
                if caller == "minorcall":
                    if tag == "mixture" and tp < MIN_RECALL * truth_n:
                        failures.append(f"minorcall found {tp} of {truth_n} (need {MIN_RECALL:.0%})")
                    if errors > MAX_FP:
                        failures.append(f"minorcall made {errors} errors on {tag} (max {MAX_FP})")
    if failures:
        sys.exit("FAIL: " + "; ".join(failures))
    print("ok")


if __name__ == "__main__":
    main()
