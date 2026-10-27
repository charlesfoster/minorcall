#!/usr/bin/env python3
"""Reproduce a small prepared-BAM differential check for dev indel calling.

This fixture is synthetic and is not a performance or accuracy benchmark.
"""
import json
import pathlib
import subprocess
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))
from test_indels import _write_fixture  # noqa: E402
from validate_minorcall_vcf import validate  # noqa: E402


def run(command, *, stdout=None):
    start = time.perf_counter()
    if stdout is None:
        completed = subprocess.run(command, text=True, capture_output=True)
    else:
        with open(stdout, "wb") as handle:
            completed = subprocess.run(command, stdout=handle, stderr=subprocess.PIPE)
    result = {
        "command": list(map(str, command)),
        "returncode": completed.returncode,
        "elapsed_seconds": time.perf_counter() - start,
        "stderr": completed.stderr.decode() if isinstance(completed.stderr, bytes) else completed.stderr,
    }
    if completed.returncode:
        raise RuntimeError(json.dumps(result, indent=2))
    return result


def records(path):
    out = {}
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        out[(f[0], int(f[1]), f[3], f[4])] = {
            "filter": f[6], "info": f[7], "qual": f[5],
        }
    return out


def main():
    out = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else ROOT / "benchmarks" / "dev_indel_validation")
    out.mkdir(parents=True, exist_ok=True)
    # These two LoFreq commands refuse to replace their own prior results.
    for name in ("indelqual.bam", "lofreq.vcf"):
        (out / name).unlink(missing_ok=True)
    fasta, _, sequence = _write_fixture(out)
    commands = []
    with (out / "untagged.sam").open("w") as handle:
        for line in (out / "reads.sam").open():
            handle.write(line if line.startswith("@") else "\t".join(line.rstrip("\n").split("\t")[:11]) + "\n")
    commands.append(run(["samtools", "sort", "-o", str(out / "untagged.bam"), str(out / "untagged.sam")]))
    commands.append(run(["lofreq", "indelqual", "--uniform", "40", "-o", str(out / "indelqual.bam"), str(out / "untagged.bam")]))
    commands.append(run(["lofreq", "alnqual", "-b", str(out / "indelqual.bam"), str(fasta)], stdout=out / "prepared.bam"))
    commands.append(run(["samtools", "index", str(out / "prepared.bam")]))
    commands.append(run(["cargo", "build", "--offline"], stdout=out / "cargo-build.stdout"))
    caller = ROOT / "target" / "debug" / "minorcall"
    commands.append(run([str(caller), "--reference", str(fasta), "--bam", str(out / "prepared.bam"), "--output", str(out / "minorcall.vcf"), "--call-indels", "--require-indelqual", "--no-default-filter", "--min-alt-count", "3", "--alignment-mode", "lofreq-lb", "--threads", "4", "--chunk-size", "37"]))
    commands.append(run(["lofreq", "call", "--call-indels", "--no-default-filter", "-f", str(fasta), "-o", str(out / "lofreq.vcf"), str(out / "prepared.bam")]))
    validated = validate(out / "minorcall.vcf", fasta)
    # LoFreq 2.1.5 omits ##contig, which bcftools norm needs for writing.
    lofreq_text = (out / "lofreq.vcf").read_text()
    (out / "lofreq.withcontig.vcf").write_text(
        lofreq_text.replace("#CHROM", f"##contig=<ID=ctg,length={len(sequence)}>\n#CHROM", 1)
    )
    for name in ("minorcall", "lofreq"):
        source = out / ("minorcall.vcf" if name == "minorcall" else "lofreq.withcontig.vcf")
        commands.append(run(["bcftools", "norm", "--no-version", "-f", str(fasta), "-c", "e", str(source), "-Ov", "-o", str(out / f"{name}.normalized.vcf")]))
    minor = records(out / "minorcall.normalized.vcf")
    legacy = records(out / "lofreq.normalized.vcf")
    report = {
        "fixture": "synthetic CIGAR indels with LoFreq-generated BI/BD and ai/ad tags; not independent truth",
        "versions": {
            "minorcall": subprocess.check_output([str(caller), "--version"], text=True).strip(),
            "lofreq": subprocess.check_output(["lofreq", "version"], text=True).strip(),
            "samtools": subprocess.check_output(["samtools", "--version"], text=True).splitlines()[0],
            "bcftools": subprocess.check_output(["bcftools", "--version"], text=True).splitlines()[0],
        },
        "commands": commands,
        "minorcall_semantic_records": validated,
        "lofreq_normalized_alleles": [list(k) for k in sorted(legacy)],
        "minorcall_normalized_alleles": [list(k) for k in sorted(minor)],
        "shared_alleles": [list(k) for k in sorted(minor.keys() & legacy.keys())],
        "minorcall_only": [list(k) for k in sorted(minor.keys() - legacy.keys())],
        "lofreq_only": [list(k) for k in sorted(legacy.keys() - minor.keys())],
        "minorcall_pass": [list(k) for k, v in sorted(minor.items()) if v["filter"] == "PASS"],
        "comparison": {str(k): {"minorcall_filter": minor[k]["filter"],
                                "minorcall_info": minor[k]["info"],
                                "lofreq_qual": legacy[k]["qual"],
                                "lofreq_info": legacy[k]["info"]}
                       for k in sorted(minor.keys() & legacy.keys())},
    }
    (out / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: report[k] for k in ("minorcall_semantic_records", "shared_alleles", "minorcall_only", "lofreq_only", "minorcall_pass")}, indent=2))


if __name__ == "__main__":
    main()
