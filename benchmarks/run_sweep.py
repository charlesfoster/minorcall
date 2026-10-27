#!/usr/bin/env python3
"""Reproducible paired synthetic SNV sweep against LoFreq 2.1.5."""

import argparse
import csv
import json
import math
import pathlib
import platform
import subprocess
import sys


ROOT = pathlib.Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests/make_fixture.py"
MEASURE = ROOT / "benchmarks/measure.py"


def run(command, **kwargs):
    return subprocess.run(command, check=True, **kwargs)


def measure(command, directory, label):
    result = subprocess.run(
        [sys.executable, str(MEASURE), str(directory / f"{label}.stdout"),
         str(directory / f"{label}.stderr"), *map(str, command)],
        capture_output=True, text=True,
    )
    data = json.loads(result.stdout)
    data["stderr_file"] = str(directory / f"{label}.stderr")
    return data


def records(path):
    result = {}
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        info = dict(item.split("=", 1) for item in fields[7].split(";") if "=" in item)
        for i, alt in enumerate(fields[4].split(",")):
            result[(fields[0], int(fields[1]), fields[3], alt)] = {
                "filter": fields[6],
                "support": int(info["AD"].split(",")[i + 1]) if "AD" in info else sum(map(int, info["DP4"].split(",")[2:])),
                "af": float(info["AF"].split(",")[i]),
                "p": float(info["PERR"].split(",")[i]) if "PERR" in info else 10 ** (-float(fields[5]) / 10),
                "quality": fields[5],
                "info": info,
            }
    return result


def score(calls, truth):
    passed = {key for key, value in calls.items() if value["filter"] == "PASS"}
    tp = len(passed & truth)
    fp = len(passed - truth)
    fn = len(truth - passed)
    return {"tp": tp, "fp": fp, "fn": fn,
            "precision": tp / (tp + fp) if tp + fp else None,
            "recall": tp / (tp + fn) if tp + fn else None}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("outdir", type=pathlib.Path)
    parser.add_argument("--depths", nargs="+", type=int, default=[100, 500])
    parser.add_argument("--frequencies", nargs="+", type=float, default=[0.02, 0.10])
    parser.add_argument("--error-rates", nargs="+", type=float, default=[0.0, 0.005])
    parser.add_argument("--contexts", nargs="+", choices=["ordinary", "homopolymer"], default=["ordinary", "homopolymer"])
    parser.add_argument("--base-quality", type=int, default=40)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    run(["cargo", "build", "--release", "--offline"], cwd=ROOT)
    manifest = {
        "python": sys.version,
        "platform": platform.platform(),
        "minorcall": subprocess.check_output([str(ROOT / "target/release/minorcall"), "--version"], text=True).strip(),
        "lofreq": subprocess.check_output(["lofreq", "version"], text=True).strip(),
        "samtools": subprocess.check_output(["samtools", "--version"], text=True).splitlines()[0],
        "bcftools": subprocess.check_output(["bcftools", "--version"], text=True).splitlines()[0],
        "preprocessing": "samtools sort/index, then lofreq alnqual -b and samtools index; parity fixtures omit overlap and missing quality",
        "comparison": "same prepared BAM; LoFreq raw and default-filtered calls, fixed Bonferroni factor 3 times FASTA bases; minorcall lofreq-lb mode",
        "base_quality": args.base_quality,
        "cases": [],
    }
    rows = []
    for depth in args.depths:
        for frequency in args.frequencies:
            for error_rate in args.error_rates:
                for context in args.contexts:
                    count = max(1, round(depth * frequency))
                    name = f"d{depth}_f{frequency:g}_e{error_rate:g}_q{args.base_quality}_{context}"
                    directory = args.outdir / name
                    run([sys.executable, str(FIXTURE), str(directory), "--parity", "--depth", str(depth),
                         "--alt-reads", str(count), "--error-rate", str(error_rate), "--context", context,
                         "--base-quality", str(args.base_quality)])
                    with (directory / "reads.lb.bam").open("wb") as bam_out, (directory / "alnqual.stderr").open("wb") as err:
                        preparation = subprocess.run(["lofreq", "alnqual", "-b", str(directory / "reads.bam"),
                                                      str(directory / "ref.fa")], stdout=bam_out, stderr=err)
                    if preparation.returncode:
                        manifest["cases"].append({"name": name, "failure": "lofreq alnqual", "exit_code": preparation.returncode})
                        continue
                    run(["samtools", "index", str(directory / "reads.lb.bam")])
                    truth_rows = list(csv.DictReader((directory / "truth.tsv").open(), delimiter="\t"))
                    truth = {(r["contig"], int(r["pos"]), r["ref"], r["alt"]) for r in truth_rows}
                    ntests = 3 * sum(len(line.strip()) for line in (directory / "ref.fa").read_text().splitlines() if not line.startswith(">"))
                    ours = measure([ROOT / "target/release/minorcall", "--reference", directory / "ref.fa",
                                    "--bam", directory / "reads.lb.bam", "--output", directory / "minorcall.vcf",
                                    "--alignment-mode", "lofreq-lb"], directory, "minorcall")
                    theirs = measure(["lofreq", "call", "-f", directory / "ref.fa", "-o", directory / "lofreq.vcf",
                                      "-m", "20", "-q", "10", "-Q", "10", "-C", "10", "-a", "0.05",
                                      "-b", str(ntests), "--no-default-filter", directory / "reads.lb.bam"], directory, "lofreq")
                    filtered = measure(["lofreq", "call", "-f", directory / "ref.fa", "-o", directory / "lofreq.filtered.vcf",
                                        "-m", "20", "-q", "10", "-Q", "10", "-C", "10", "-a", "0.05",
                                        "-b", str(ntests), directory / "reads.lb.bam"], directory, "lofreq_filtered")
                    case = {"name": name, "depth": depth, "frequency": frequency,
                            "error_rate": error_rate, "context": context,
                            "truth": [list(x) for x in sorted(truth)], "minorcall_measure": ours,
                            "lofreq_raw_measure": theirs, "lofreq_filtered_measure": filtered}
                    if ours["exit_code"] or theirs["exit_code"] or filtered["exit_code"]:
                        case["failure"] = "caller exit"
                        manifest["cases"].append(case)
                        continue
                    minor = records(directory / "minorcall.vcf")
                    lofreq = records(directory / "lofreq.vcf")
                    lofreq_filtered = records(directory / "lofreq.filtered.vcf")
                    case["minorcall_score"] = score(minor, truth)
                    case["lofreq_score"] = score(lofreq_filtered, truth)
                    case["discrepancies"] = []
                    case["shared_quality_comparisons"] = []
                    for key in sorted(set(minor) | set(lofreq)):
                        a, b = minor.get(key), lofreq.get(key)
                        filtered_record = lofreq_filtered.get(key)
                        reason = None
                        if a is None:
                            reason = "LoFreq emitted an allele absent from usable minorcall evidence"
                        elif b is None:
                            reason = ("minorcall PASS allele absent from LoFreq raw calls" if a["filter"] == "PASS"
                                      else "minorcall retains a filtered candidate; LoFreq raw call omits it")
                        elif a["support"] != b["support"]:
                            reason = "molecule support differs after input/read processing"
                        elif abs(a["af"] - b["af"]) > 1e-6:
                            reason = "allele-fraction denominator differs"
                        elif (a["filter"] == "PASS") != (filtered_record is not None and filtered_record["filter"] == "PASS"):
                            reason = "default filter policies differ"
                        if a and b:
                            minor_null_phred = -10 * math.log10(a["p"])
                            quality_delta = minor_null_phred - float(b["quality"])
                            case["shared_quality_comparisons"].append({"allele": list(key),
                                "minorcall_null_phred": minor_null_phred, "lofreq_QUAL": float(b["quality"]),
                                "delta": quality_delta,
                                "note": "LoFreq QUAL encodes null p-value; minorcall QUAL is missing by VCF assertion semantics"})
                            if abs(quality_delta) > 1.1 and reason is None:
                                reason = "null-tail statistic differs beyond LoFreq integer QUAL rounding"
                        if reason is not None:
                            case["discrepancies"].append({"allele": list(key), "minorcall": a, "lofreq": b,
                                "lofreq_default_filter": filtered_record,
                                "reason": reason})
                    for label, calls, measurement in [("minorcall", minor, ours), ("lofreq", lofreq_filtered, filtered)]:
                        truth_key = next(iter(truth))
                        score_row = score(calls, truth)
                        truth_call = calls.get(truth_key)
                        estimate = truth_call["af"] if truth_call and truth_call["filter"] == "PASS" else None
                        rows.append({"case": name, "caller": label, **score_row,
                                     "frequency_error": abs(estimate - count / depth) if estimate is not None else "",
                                     "runtime_seconds": measurement["elapsed_seconds"],
                                     "peak_rss_bytes": measurement["peak_rss_bytes"],
                                     "failure": ""})
                    manifest["cases"].append(case)
                    print(f"{name}: minorcall {case['minorcall_score']} LoFreq {case['lofreq_score']}", flush=True)
    (args.outdir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    if rows:
        with (args.outdir / "metrics.tsv").open("w", newline="") as output:
            writer = csv.DictWriter(output, fieldnames=list(rows[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
    return 0


if __name__ == "__main__":
    sys.exit(main())
