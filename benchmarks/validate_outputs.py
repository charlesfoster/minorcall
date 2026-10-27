#!/usr/bin/env python3
"""BCF/BGZF round trips plus reference and semantic VCF checks for a sweep."""

import argparse
import json
import pathlib
import subprocess
import sys
import tempfile

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "tests"))
from validate_minorcall_vcf import validate  # noqa: E402


def run(*command):
    return subprocess.run(command, capture_output=True, text=True, check=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("sweep", type=pathlib.Path)
    args = parser.parse_args()
    results = []
    for vcf in sorted(args.sweep.glob("*/minorcall.vcf")):
        reference = vcf.parent / "ref.fa"
        item = {"case": vcf.parent.name, "vcf": str(vcf)}
        try:
            item["semantic_records"] = validate(vcf, reference)
            original = run("bcftools", "view", "-H", str(vcf)).stdout
            with tempfile.TemporaryDirectory() as name:
                temp = pathlib.Path(name)
                for fmt, suffix in [("z", "vcf.gz"), ("b", "bcf")]:
                    converted = temp / f"roundtrip.{suffix}"
                    run("bcftools", "view", f"-O{fmt}", "-o", str(converted), str(vcf))
                    if run("bcftools", "view", "-H", str(converted)).stdout != original:
                        raise ValueError(f"{suffix} records changed on round trip")
                run("bcftools", "norm", "-f", str(reference), "-c", "e", str(vcf),
                    "-Ov", "-o", str(temp / "normalized.vcf"))
            item["status"] = "PASS"
        except (ValueError, subprocess.CalledProcessError) as exc:
            item["status"] = "FAIL"
            item["error"] = str(exc)
        results.append(item)
    report = {"vcf_version": "4.5", "independent_parser": "bcftools view",
              "semantic_validator": "tests/validate_minorcall_vcf.py",
              "reference_check": "bcftools norm -f ref.fa -c e",
              "roundtrips": ["BGZF VCF", "BCF"],
              "external_ebi_validator": "not run: available upstream grammar supports VCF through 4.4, not 4.5",
              "independent_java_parser": "not run: developing HTSJDK 6.0 supports VCF 4.5 but Gradle distribution download was unavailable",
              "results": results}
    (args.sweep / "conformance.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"{sum(x['status'] == 'PASS' for x in results)}/{len(results)} VCF outputs passed")
    return 0 if results and all(x["status"] == "PASS" for x in results) else 1


if __name__ == "__main__":
    sys.exit(main())
