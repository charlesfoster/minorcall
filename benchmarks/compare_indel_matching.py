#!/usr/bin/env python3
"""Old (exact) against new (haplotype) indel matching on stored caller outputs.

Reads the score tables `run.py <dataset> --stage score --results-dir DIR/<dataset>` wrote (one TSV per
dataset, every indel-matching mode in it) and, for errsim (not a suite dataset: calls.tsv per preset and
the truth VCFs), scores the stored calls itself. Writes one markdown comparison.

    python compare_indel_matching.py RESULTS_DIR OUT.md [--errsim ~/path/to/errsim]
"""
import argparse
import collections
import csv
import pathlib
import re
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from minorbench import callers as C   # noqa: E402
from minorbench import score as S   # noqa: E402
from minorbench.datasets import REGISTRY   # noqa: E402
from minorbench.util import read_fasta   # noqa: E402

FLOOR_SHOWN = [("0", "no floor"), ("0.01", "1% floor")]


def suite_tables(path, floor):
    """{(group_key, caller): {mode: sums}} summed over the samples with truth (found) or all samples (errors)."""
    acc = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.Counter()))
    with open(path) as h:
        for r in csv.DictReader(h, delimiter="\t"):
            if float(r["floor"]) != float(floor):
                continue
            a = acc[r["caller"]][r["indel_match"]]
            if int(r["truth_indel"]):
                a["found"] += int(r["tp_indel"])
                a["truth"] += int(r["truth_indel"])
                a["unsup"] += int(r["truth_unsup"])
                a["found_sup"] += int(r["tp_indel_sup"])
            a["errors"] += int(r["errors_indel"])
            a["runs"] += 1
    return acc


def md_suite(name, path, floor, label, stored=None, current=None):
    """Markdown table for one dataset: exact (old rule, as scored now), stored (the suite's earlier results,
    before the lower-case-truth fix), haplotype; found of all truth and of the truth the reads support."""
    acc = suite_tables(path, floor)
    old = suite_tables(stored, floor) if stored else {}
    if current:
        acc["minorcall final1 (current build, VCFs)"] = {m: current[(float(floor), m)] for m in ("exact", "hap")}
    out = [f"#### {name}, {label}", "",
           "| caller | indel truth | not supported by reads | found, stored | found, exact | found, haplotype | "
           "found of supported, exact | found of supported, haplotype | indel errors, stored | indel errors, exact | "
           "indel errors, haplotype |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for caller in sorted(acc):
        e, h = acc[caller].get("exact"), acc[caller].get("hap")
        if not e or not h:
            continue
        o = old.get(caller, {}).get("exact", e)
        sup = e["truth"] - e["unsup"]
        out.append(f"| {caller} | {e['truth']} | {e['unsup']} | {o['found']} | {e['found']} | {h['found']} | "
                   f"{e['found_sup']}/{sup} | {h['found_sup']}/{sup} | {o['errors']} | {e['errors']} | {h['errors']} |")
    return out + [""]


def vcf_calls(path):
    """Call rows from a minorcall VCF as the suite's wrapper reads it (FILTER PASS = default call)."""
    rows = []
    for chrom, pos, ref, alts, flt, info, _ in C.vcf_records(path):
        for alt, af in zip(alts, info["AF"].split(",")):
            rows.append(dict(chrom=chrom, pos=pos, ref=ref, alt=alt, af=af, default=str(flt == "PASS"), score="0"))
    return rows


def current_build(name, root):
    """Rows like suite_tables() for the current build's VCFs (`<root>/<set>/<sample>.vcf`), scored per sample."""
    ds = REGISTRY[name]
    acc = collections.defaultdict(collections.Counter)
    for s in ds.samples():
        vcf = pathlib.Path(root) / (f"hcmv_{s['sample'][:2]}" if name == "hcmv" else name) / f"{s['sample']}.vcf"
        if not vcf.exists():
            continue
        for mode in ("exact", "hap"):
            truth, seqs = ds.truth_and_seqs(s, mode)
            calls = S.collapse(vcf_calls(vcf), seqs)
            r = S.score_sample(calls, truth, ds.cap(s), floors=[0.0, 0.01])
            for fl in r:
                a = acc[(fl["floor"], mode)]
                if fl["truth_indel"]:
                    a["found"] += fl["tp_indel"]
                    a["truth"] += fl["truth_indel"]
                    a["unsup"] += fl["truth_unsup"]
                    a["found_sup"] += fl["tp_indel_sup"]
                a["errors"] += fl["errors_indel"]
    return acc


def errsim_tables(root, final_vcfs=None):
    root = pathlib.Path(root)
    seqs = read_fasta(root / "suite" / "ref.fa")
    results = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
    for d in sorted((root / "results").glob("*_s?")):
        t = root / "suite" / "data" / d.name / "truth.vcf"
        tf = d.parent / f".truth_{d.name}.tsv"
        with open(tf, "w") as h:
            h.write("chrom\tpos\tref\talt\n")
            for line in open(t):
                if line[0] != "#":
                    f = line.split("\t")
                    h.write(f"{f[0]}\t{f[1]}\t{f[3]}\t{f[4]}\n")
        sources = {c: [dict(r, chrom="ref") for r in S.tsv(d / "calls.tsv") if r["caller"] == c]
                   for c in ("minorcall", "minorcall_ctx", "lofreq")}
        sources = {f"{c} (stored, old build)": v for c, v in sources.items()}
        if final_vcfs and (pathlib.Path(final_vcfs) / f"{d.name}.vcf").exists():
            sources["minorcall (final1 build)"] = vcf_calls(pathlib.Path(final_vcfs) / f"{d.name}.vcf")
        for caller, rows in sources.items():
            calls = S.collapse(rows, seqs)
            for mode in ("exact", "hap"):
                truth = S.Truth(seqs, tf, indel_match=mode, unsupported_file=None)
                r = S.score_sample(calls, truth, float("inf"), floors=[0.0])[0]
                a = results[caller][mode]
                a["found"] += r["tp_indel"]
                a["truth"] += r["truth_indel"]
                a["errors"] += r["errors_indel"]
        tf.unlink()
    return results


def md_errsim(results, unsup_note):
    out = ["#### errsim (14 NEAT presets x seeds, 126 truth indels), no floor", "",
           f"{unsup_note}", "",
           "| caller | indel truth | found, exact | found, haplotype | indel errors, exact | indel errors, haplotype |",
           "|---|---|---|---|---|---|"]
    for caller, m in results.items():
        e, h = m["exact"], m["hap"]
        out.append(f"| {caller} | {e['truth']} | {e['found']} | {h['found']} | {e['errors']} | {h['errors']} |")
    return out + [""]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("results_dir")
    p.add_argument("out")
    p.add_argument("--stored", help="folder with the same layout scored before the lower-case fix (column 'stored')")
    p.add_argument("--current-vcfs", help="v2/runs/final1-style folder of the current build's VCFs (hcmv_TA, hcmv_TM, cleanplex, flu)")
    p.add_argument("--errsim")
    p.add_argument("--errsim-vcfs", help="folder of <preset>.vcf from a current build")
    a = p.parse_args()
    lines = []
    for name in ("hcmv", "cleanplex", "twist_mix", "flu"):
        path = pathlib.Path(a.results_dir) / name / f"{name}.tsv"
        if path.exists():
            cur = current_build(name, a.current_vcfs) if a.current_vcfs and name != "twist_mix" else None
            for floor, label in FLOOR_SHOWN:
                lines += md_suite(name, path, floor, label,
                                  pathlib.Path(a.stored) / name / f"{name}.tsv" if a.stored else None, cur)
    if a.errsim:
        lines += md_errsim(errsim_tables(a.errsim, a.errsim_vcfs),
                           "errsim has no unsupported-truth list here: the audit's cause (1) rows (6) are left in the denominator.")
    pathlib.Path(a.out).write_text("\n".join(lines))


if __name__ == "__main__":
    main()
