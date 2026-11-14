"""Real indexed-BAM-to-VCF checks; requires samtools and bcftools."""

import os
import json
import math
import pathlib
import shutil
import subprocess
import tempfile
import unittest

from make_fixture import make, make_indels
from validate_minorcall_vcf import validate


ROOT = pathlib.Path(__file__).resolve().parents[1]


def records(vcf):
    return [line.split("\t") for line in vcf.read_text().splitlines() if not line.startswith("#")]


def summary(vcf, without=()):
    """Audit summary; `without` drops key prefixes (temporary work paths) at any depth."""
    def strip(value):
        if isinstance(value, dict):
            return {k: strip(v) for k, v in value.items() if not k.startswith(tuple(without))}
        return [strip(v) for v in value] if isinstance(value, list) else value
    return strip(json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())["summary"])


@unittest.skipUnless(shutil.which("samtools") and shutil.which("bcftools"),
                     "samtools and bcftools are required")
class EndToEnd(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # MINORCALL_BIN names a binary that is already built (CI); otherwise build one.
        if os.environ.get("MINORCALL_BIN"):
            cls.binary = pathlib.Path(os.environ["MINORCALL_BIN"]).resolve()
            return
        subprocess.run(["cargo", "build", "--quiet"], cwd=ROOT, check=True)
        cls.binary = ROOT / "target/debug/minorcall"

    def call(self, directory, *extra, output="calls.vcf", indels=False):
        vcf = directory / output
        command = [str(self.binary), "call", "-r", str(directory / "ref.fa"),
                   "-b", str(directory / "reads.bam"), "-o", str(vcf), "--quiet",
                   *([] if indels else ["--no-indels"]), *extra]
        proc = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        return vcf

    def roundtrip(self, directory, vcf):
        """vcf.gz and bcf conversions keep the records; bcftools norm accepts them."""
        baseline = subprocess.check_output(["bcftools", "view", "-H", str(vcf)])
        for fmt, suffix in [("z", "vcf.gz"), ("b", "bcf")]:
            converted = directory / f"converted.{suffix}"
            subprocess.run(["bcftools", "view", f"-O{fmt}", "-o", str(converted), str(vcf)], check=True)
            self.assertEqual(baseline, subprocess.check_output(["bcftools", "view", "-H", str(converted)]))
        subprocess.run(["bcftools", "norm", "-f", str(directory / "ref.fa"), "-c", "e", str(vcf),
                        "-Ov", "-o", str(directory / "normalized.vcf")], check=True)

    def test_snv_records_filters_audit_and_roundtrips(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            make(directory)
            vcf = self.call(directory, "--targets", str(directory / "targets.bed"),
                            "--primers", str(directory / "primer-mask.bed"), "--no-default-filter")
            self.assertEqual(validate(vcf, directory / "ref.fa"), 2)
            self.assertIn("##minorcall_min_af=0", vcf.read_text())
            first, other = records(vcf)
            self.assertEqual((first[0], first[1], first[3], first[4]), ("virus", "51", "G", "T"))
            self.assertEqual(first[5:7], [".", "PASS"])
            self.assertIn("DP=200;AD=188,12;OD=0;AF=0.06000000;", first[7])
            self.assertIn("SAF=6;SAR=6", first[7])
            info = dict(kv.split("=", 1) for kv in first[7].split(";") if "=" in kv)
            self.assertGreaterEqual(float(info["LPERR"]), -math.log10(float(info["PERR"])) - 1e-3)
            self.assertEqual(other[1], "186")
            self.assertIn("LOW_DEPTH", other[6])
            audit = summary(vcf)
            self.assertEqual(audit["missing_base_qualities"], 80)
            self.assertEqual(audit["missing_mapping_qualities"], 80)
            self.assertEqual(audit["pass_alleles"], 1)
            self.roundtrip(directory, vcf)

            # The default output keeps only PASS records, in every output format.
            default = self.call(directory)
            self.assertEqual(validate(default, directory / "ref.fa"), 1)
            self.assertIn("##minorcall_filter_policy=pass_only", default.read_text())
            expected = subprocess.check_output(["bcftools", "view", "-H", str(default)])
            for suffix in ["vcf.gz", "bcf"]:
                output = self.call(directory, output=f"calls.{suffix}")
                self.assertEqual(expected, subprocess.check_output(["bcftools", "view", "-H", str(output)]))

    def test_genotype_is_opt_in_and_follows_the_allele_fraction(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            make(directory, alt_reads=20, second_alt_reads=12, alt_one_strand=True, include_edges=False)
            self.assertNotIn("\tGT:", self.call(directory, "--no-default-filter").read_text())
            vcf = self.call(directory, "--no-default-filter", "--genotype-min-af", "0.08")
            self.assertEqual(validate(vcf, directory / "ref.fa"), 2)
            self.assertIn("##FORMAT=<ID=GT,", vcf.read_text())
            for row in records(vcf):
                genotype, *_, fraction = row[9].split(":")
                self.assertEqual(genotype == "1", float(fraction) >= 0.08)

    def test_multiallelic_and_default_strand_filter(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            make(directory, alt_reads=20, second_alt_reads=12, alt_one_strand=True, include_edges=False)
            vcf = self.call(directory, "--no-default-filter")
            self.assertEqual(validate(vcf, directory / "ref.fa"), 2)
            rows = records(vcf)
            self.assertEqual({r[4] for r in rows}, {"A", "T"})
            self.assertTrue(all("STRAND_BIAS" in r[6] for r in rows))
            self.assertEqual({r[7].split(";OD=")[0] for r in rows}, {"DP=200;AD=168,12", "DP=200;AD=168,20"})

    def test_threads_give_identical_output(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            make_indels(directory)
            args = ["--min-alt-count", "3", "--chunk-size", "37"]
            single = self.call(directory, "--threads", "1", *args, output="single.vcf", indels=True)
            parallel = self.call(directory, "--threads", "4", *args, output="parallel.vcf", indels=True)
            self.assertEqual(single.read_text(), parallel.read_text())
            self.assertEqual(summary(single, ['output_']), summary(parallel, ['output_']))

    def test_strand_test_modes(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            make(directory, alt_reads=20, alt_one_strand=True, include_edges=False)
            outcomes = {}
            for mode, extra in [("fisher", []), ("sor", []), ("both", []), ("both", ["--sor-max", "50"])]:
                vcf = self.call(directory, "--no-default-filter", "--strand-test", mode, *extra)
                validate(vcf, directory / "ref.fa")
                outcomes[(mode, tuple(extra))] = records(vcf)[0][6]
            self.assertEqual(outcomes[("fisher", ())], "STRAND_BIAS")
            self.assertEqual(outcomes[("sor", ())], "STRAND_BIAS")
            self.assertEqual(outcomes[("both", ())], "STRAND_BIAS")
            self.assertEqual(outcomes[("both", ("--sor-max", "50"))], "PASS")

    def test_indels_insertions_deletion_repeat_and_multiallelic(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            fasta, _, reference = make_indels(directory)
            vcf = self.call(directory, "--min-alt-count", "3", "--no-default-filter", indels=True)
            rows = records(vcf)
            self.assertEqual(validate(vcf, fasta), len(rows))
            raw = vcf.read_text()
            for bad in [raw.replace("VARIANT_TYPE=INS", "VARIANT_TYPE=DEL", 1),
                        raw.replace("REALN=0", "REALN=99", 1),
                        raw.replace("IEQ=", "UNDECLARED=", 1),
                        raw.replace("\tPASS\t", "\t.\t", 1)]:
                invalid = directory / "invalid.vcf"
                invalid.write_text(bad)
                with self.assertRaises((ValueError, KeyError)):
                    validate(invalid, fasta)
            alleles = {(row[0], int(row[1]), row[3], row[4]) for row in rows}
            self.assertTrue(any(len(alt) > len(ref) and "C" in alt for _, _, ref, alt in alleles), alleles)
            self.assertTrue(any(len(ref) > len(alt) for _, _, ref, alt in alleles), alleles)
            # Both inserted sequences at the multiallelic site occur.
            inserted = {alt[1:] for _, _, ref, alt in alleles if len(alt) > len(ref)}
            self.assertTrue({"C", "G"}.issubset(inserted), alleles)
            for _, pos, ref, _ in alleles:
                self.assertEqual(reference[pos - 1:pos - 1 + len(ref)], ref)
            self.roundtrip(directory, vcf)


if __name__ == "__main__":
    unittest.main()
