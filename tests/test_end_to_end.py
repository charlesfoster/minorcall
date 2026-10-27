"""Real indexed-BAM-to-VCF checks; requires samtools and bcftools."""

import pathlib
import json
import shutil
import subprocess
import tempfile
import unittest

from make_fixture import make
from validate_minorcall_vcf import validate


ROOT = pathlib.Path(__file__).resolve().parents[1]


@unittest.skipUnless(shutil.which("samtools") and shutil.which("bcftools"),
                     "samtools and bcftools are required")
class EndToEnd(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        subprocess.run(["cargo", "build", "--quiet"], cwd=ROOT, check=True)
        cls.binary = ROOT / "target/debug/minorcall"

    def call(self, directory, *extra):
        vcf = directory / "calls.vcf"
        command = [str(self.binary), "--reference", str(directory / "ref.fa"),
                   "--bam", str(directory / "reads.bam"), "--output", str(vcf), *extra]
        proc = subprocess.run(command, capture_output=True, text=True)
        return proc, vcf

    def test_overlap_missing_quality_and_roundtrips(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            make(directory)
            proc, vcf = self.call(directory, "--targets", str(directory / "targets.bed"),
                                  "--primers", str(directory / "primer-mask.bed"),
                                  "--no-default-filter")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(validate(vcf, directory / "ref.fa"), 2)
            record = [line for line in vcf.read_text().splitlines() if not line.startswith("#")][0].split("\t")
            self.assertEqual((record[0], record[1], record[3], record[4]), ("virus", "51", "G", "T"))
            self.assertEqual(record[6], "PASS")
            self.assertIn("DP=200;AD=188,12;OD=0;", record[7])
            self.assertIn("SAF=6;SAR=6", record[7])
            self.assertEqual(record[5], ".")
            other_record = [line for line in vcf.read_text().splitlines() if not line.startswith("#")][1].split("\t")
            self.assertEqual(other_record[1], "186")
            self.assertIn("LOW_DEPTH", other_record[6])
            audit = json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())
            self.assertEqual(audit["summary"]["missing_base_qualities"], 80)
            self.assertEqual(audit["summary"]["missing_mapping_qualities"], 80)
            self.assertEqual(audit["summary"]["pass_alleles"], 1)
            for fmt, suffix in [("z", "vcf.gz"), ("b", "bcf")]:
                converted = directory / f"calls.{suffix}"
                subprocess.run(["bcftools", "view", f"-O{fmt}", "-o", str(converted), str(vcf)], check=True)
                initial = subprocess.check_output(["bcftools", "view", "-H", str(vcf)])
                after = subprocess.check_output(["bcftools", "view", "-H", str(converted)])
                self.assertEqual(initial, after)
            subprocess.run(["bcftools", "norm", "-f", str(directory / "ref.fa"),
                            "-c", "e", str(vcf), "-Ov", "-o", str(directory / "normalized.vcf")], check=True)

    def test_multiallelic_and_strand_filter(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            make(directory, depth=200, alt_reads=20, second_alt_reads=12,
                 alt_one_strand=True, include_edges=False)
            proc, vcf = self.call(directory, "--no-default-filter")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(validate(vcf, directory / "ref.fa"), 2)
            records = [line.split("\t") for line in vcf.read_text().splitlines() if not line.startswith("#")]
            self.assertEqual({r[4] for r in records}, {"A", "T"})
            self.assertTrue(all("STRAND_BIAS" in r[6] for r in records))
            self.assertEqual({r[7].split(";OD=")[0] for r in records}, {"DP=200;AD=168,12", "DP=200;AD=168,20"})

    def test_depth_limit_and_primer_mask(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            make(directory, include_edges=False)
            proc, _ = self.call(directory, "--max-depth", "100")
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("refusing possible truncation", proc.stderr)
            (directory / "truth-mask.bed").write_text("virus\t50\t51\n")
            proc, vcf = self.call(directory, "--primers", str(directory / "truth-mask.bed"))
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(validate(vcf, directory / "ref.fa"), 0)
            (directory / "left-target.bed").write_text("virus\t0\t50\n")
            proc, vcf = self.call(directory, "--targets", str(directory / "left-target.bed"))
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(validate(vcf, directory / "ref.fa"), 0)
            (directory / "site-target.bed").write_text("virus\t50\t51\n")
            proc, vcf = self.call(directory, "--targets", str(directory / "site-target.bed"))
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(validate(vcf, directory / "ref.fa"), 1)

    def test_missing_lofreq_alignment_qualities_abstain(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            make(directory, include_edges=False)
            proc, vcf = self.call(directory, "--alignment-mode", "lofreq-lb",
                                  "--require-alnqual")
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("no usable lb alignment qualities", proc.stderr)
            self.assertFalse(vcf.exists())

    def test_parallel_chunks_match_single_worker(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            make(directory, depth=200, alt_reads=12, include_edges=True)
            proc, single = self.call(directory, "--threads", "1", "--chunk-size", "37")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            single_text = single.read_text()
            single_summary = json.loads(pathlib.Path(str(single) + ".audit.json").read_text())["summary"]
            proc, parallel = self.call(directory, "--threads", "4", "--chunk-size", "37")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(single_text, parallel.read_text())
            parallel_summary = json.loads(pathlib.Path(str(parallel) + ".audit.json").read_text())["summary"]
            self.assertEqual(single_summary, parallel_summary)

    def test_indels_abstain_without_bi_bd(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            make(directory, include_edges=True)
            proc, vcf = self.call(directory, "--call-indels", "--require-indelqual")
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("no usable BI/BD", proc.stderr)
            self.assertFalse(vcf.exists())

    def test_default_pass_filter_and_native_output_formats(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            make(directory)
            proc, vcf = self.call(directory)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(validate(vcf, directory / "ref.fa"), 1)
            self.assertIn("##minorcall_filter_policy=pass_only", vcf.read_text())
            audit = json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())
            self.assertGreater(audit["summary"]["candidate_alleles"],
                               audit["summary"]["pass_alleles"])
            expected = subprocess.check_output(["bcftools", "view", "-H", str(vcf)])
            for suffix in ["vcf.gz", "bcf"]:
                output = directory / f"calls.{suffix}"
                command = [str(self.binary), "call", "--reference", str(directory / "ref.fa"),
                           "--bam", str(directory / "reads.bam"), "--output", str(output),
                           "--quiet"]
                result = subprocess.run(command, capture_output=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(expected,
                                 subprocess.check_output(["bcftools", "view", "-H", str(output)]))
                subprocess.run(["bcftools", "norm", "-f", str(directory / "ref.fa"),
                                "-c", "e", str(output), "-Ov", "-o", str(directory / "norm.vcf")],
                               check=True, capture_output=True)
            for fmt in ["vcf", "vcf-gz", "bcf"]:
                command = [str(self.binary), "call", "--reference", str(directory / "ref.fa"),
                           "--bam", str(directory / "reads.bam"), "--output", "-",
                           "--output-format", fmt, "--quiet"]
                result = subprocess.run(command, cwd=directory, capture_output=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                stream = directory / f"stream.{fmt}"
                stream.write_bytes(result.stdout)
                self.assertEqual(expected,
                                 subprocess.check_output(["bcftools", "view", "-H", str(stream)]))
                self.assertFalse((directory / "minorcall.audit.json").exists())
            result = subprocess.run(
                [str(self.binary), "call", "--reference", str(directory / "ref.fa"),
                 "--bam", str(directory / "reads.bam"), "--quiet"],
                cwd=directory, capture_output=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(expected, subprocess.check_output(
                ["bcftools", "view", "-H", "-"], input=result.stdout))


if __name__ == "__main__":
    unittest.main()
