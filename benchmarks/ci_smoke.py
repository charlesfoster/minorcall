#!/usr/bin/env python3
"""Self-contained check, no downloads (about half a minute):

    pixi run python ci_smoke.py [--minorcall PATH]

Simulates a mixture on a random 5 kb genome with ART (every variant on its own haplotype, read
fraction = allele fraction) and a variant-free control, calls with minorcall and LoFreq, scores
with the suite's scorer and fails if minorcall's recall or false-positive count leaves its band.
"""
import argparse
import os
import pathlib
import random
import sys
import tempfile

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
env_bin = HERE / ".pixi" / "envs" / "default" / "bin"
if env_bin.is_dir():
    os.environ["PATH"] = f"{env_bin}{os.pathsep}{os.environ['PATH']}"

from minorbench import callers as C   # noqa: E402
from minorbench import score as S     # noqa: E402
from minorbench.util import sh, write_fasta   # noqa: E402

LENGTH, DEPTH, EDGE, SEED = 5000, 2000, 150, 7
LEVELS = [0.02, 0.05, 0.10]             # three variants per level: SNV, 1 bp insertion, 3 bp deletion
MIN_RECALL = 0.85                        # minorcall, default calls, of 9 truth variants
MAX_FP = 2                               # default-call errors, per dataset (mixture and control)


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
    p.add_argument("--minorcall", default=str(HERE.parent / "target" / "release" / "minorcall"))
    p.add_argument("--seed", type=int, default=SEED, help="simulation seed (the band was calibrated on 7, 8, 9)")
    a = p.parse_args()
    rng = random.Random(a.seed)
    ref = "".join(rng.choice("ACGT") for _ in range(LENGTH))
    variants = plan(ref, rng)
    failures = []
    with tempfile.TemporaryDirectory() as tmp:
        work = pathlib.Path(tmp)
        write_fasta(work / "ref.fa", {"smoke": ref})
        sh(f"bwa index {work / 'ref.fa'} 2>/dev/null && samtools faidx {work / 'ref.fa'}")
        (work / "truth.tsv").write_text("chrom\tpos\tref\talt\n" + "".join(
            f"smoke\t{pos + 1}\t{r}\t{alt}\n" for pos, r, alt, _ in variants))
        (work / "ignore.tsv").write_text(
            f"chrom\tstart\tend\tref\talt\nsmoke\t1\t{EDGE}\t*\t*\nsmoke\t{LENGTH - EDGE}\t{LENGTH}\t*\t*\n")
        seqs = {"smoke": ref}
        bams = {"mixture": simulate(work, ref, variants, "mixture", 100 + a.seed),
                "control": simulate(work, ref, [], "control", 200 + a.seed)}
        print(f"{'dataset':9} {'caller':10} {'truth found':>11} {'errors':>7}")
        for tag, bam in bams.items():
            truth = S.Truth(seqs, work / "truth.tsv" if tag == "mixture" else None, work / "ignore.tsv")
            for caller in ("minorcall", "lofreq"):
                out = work / f"{tag}_{caller}"
                rows = C.run_caller(caller, C.Job(tag, bam, work / "ref.fa", out, 4, a.minorcall))
                r = S.score_sample(S.collapse(rows, seqs), truth,
                                   float("inf"), [0.0])[0]
                print(f"{tag:9} {caller:10} {r['tp']:>6}/{r['truth_n']:<4} {r['errors_snv'] + r['errors_indel']:>7}")
                if caller == "minorcall":
                    if tag == "mixture" and r["tp"] < MIN_RECALL * r["truth_n"]:
                        failures.append(f"minorcall found {r['tp']} of {r['truth_n']} (need {MIN_RECALL:.0%})")
                    if r["errors_snv"] + r["errors_indel"] > MAX_FP:
                        failures.append(f"minorcall made {r['errors_snv'] + r['errors_indel']} errors on {tag} (max {MAX_FP})")
    if failures:
        sys.exit("FAIL: " + "; ".join(failures))
    print("ok")


if __name__ == "__main__":
    main()
