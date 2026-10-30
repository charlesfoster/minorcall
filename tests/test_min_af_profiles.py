"""--min-af (LOW_AF), --profile and the significant-calls-by-AF audit, on a real indexed BAM.

One site carries two alternate alleles, G>T in 6% and G>A in 2% of 1000 clean Q40
molecules; both are overwhelmingly significant, so only the allele-fraction floor
decides which PASS.
"""

import json
import pathlib
import shutil
import subprocess
import tempfile
import unittest

from make_fixture import make
from validate_minorcall_vcf import validate

ROOT = pathlib.Path(__file__).resolve().parents[1]


def records(vcf):
    out = {}
    for line in pathlib.Path(vcf).read_text().splitlines():
        if line and not line.startswith("#"):
            f = line.split("\t")
            out[f[4]] = f[6]
    return out


def body(path):
    return [l for l in pathlib.Path(path).read_text().splitlines() if not l.startswith("#")]


@unittest.skipUnless(shutil.which("samtools"), "samtools is required")
class MinAfAndProfiles(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        subprocess.run(["cargo", "build", "--quiet"], cwd=ROOT, check=True)
        cls.binary = ROOT / "target/debug/minorcall"
        cls.tmp = tempfile.TemporaryDirectory()
        cls.dir = pathlib.Path(cls.tmp.name)
        cls.ref, cls.bam = make(cls.dir, depth=1000, alt_reads=60, second_alt_reads=20,
                                include_edges=False)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def call(self, name, *extra, check=True, bam=None, ref=None):
        vcf = self.dir / f"{name}.vcf"
        result = subprocess.run(
            [str(self.binary), "call", "--reference", str(ref or self.ref), "--bam", str(bam or self.bam),
             "--output", str(vcf), "--no-default-filter", "--no-color", *extra],
            capture_output=True, text=True)
        if check:
            self.assertEqual(result.returncode, 0, result.stderr)
            validate(vcf, ref or self.ref)
        return result, vcf

    def test_default_has_no_floor(self):
        base, vcf = self.call("base")
        self.assertEqual(records(vcf), {"T": "PASS", "A": "PASS"})
        header = vcf.read_text()
        self.assertIn("##minorcall_min_af=0\n", header)
        self.assertNotIn("minorcall_min_af_indel", header)
        self.assertNotIn("minorcall_profile", header)
        self.assertIn("##FILTER=<ID=LOW_AF,", header)
        for notice in ("floor", "Profile", "need confirming"):
            self.assertNotIn(notice, base.stderr)
        _, vcf0 = self.call("zero", "--min-af", "0")
        self.assertEqual(body(vcf), body(vcf0))

    def test_min_af_adds_low_af_without_changing_the_evidence(self):
        _, base = self.call("base2")
        result, vcf = self.call("floor", "--min-af", "0.03")
        self.assertEqual(records(vcf), {"T": "PASS", "A": "LOW_AF"})
        self.assertIn("##minorcall_min_af=0.03", vcf.read_text())
        # Only the FILTER column and AS_FILTER change; DP/AD/AF/PERR/PCORR are untouched.
        stripped = [line.replace("LOW_AF", "PASS") for line in body(vcf)]
        self.assertEqual(body(base), stripped)
        # An allele exactly at the floor is kept.
        _, at = self.call("at", "--min-af", "0.02")
        self.assertEqual(records(at), {"T": "PASS", "A": "PASS"})
        self.assertIn("1 otherwise passing allele below the 3% allele-fraction floor",
                      " ".join(result.stderr.split()))
        audit = json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())
        self.assertEqual(audit["settings"]["min_af"], 0.03)
        by_af = audit["significant_calls_by_af"]
        self.assertEqual(by_af["removed_by_min_af"], {"snv": 1, "indel": 0})
        self.assertEqual(by_af["snv"]["1-2%"]["alleles"] + by_af["snv"]["2-5%"]["alleles"], 1)
        self.assertEqual(by_af["snv"][">=5%"]["alleles"], 1)
        self.assertIsNone(by_af["noise_floor_estimate"])

    def test_invalid_floor_is_rejected(self):
        for value in ("1.5", "-0.1", "nan"):
            result, _ = self.call("bad", f"--min-af={value}", check=False)
            self.assertNotEqual(result.returncode, 0, value)

    def test_profiles_set_documented_floors_and_flags_override(self):
        _, vcf = self.call("surv", "--profile", "surveillance")
        self.assertEqual(records(vcf), {"T": "PASS", "A": "LOW_AF"})
        self.assertIn("##minorcall_profile=surveillance", vcf.read_text())
        _, vcf = self.call("within", "--profile", "within-host")
        self.assertEqual(records(vcf), {"T": "PASS", "A": "PASS"})
        self.assertIn("##minorcall_min_af=0.01", vcf.read_text())
        # An explicit --min-af beats the profile in either direction.
        _, vcf = self.call("override", "--profile", "surveillance", "--min-af", "0.01")
        self.assertEqual(records(vcf), {"T": "PASS", "A": "PASS"})
        _, vcf = self.call("override2", "--profile", "within-host", "--min-af", "0.1")
        self.assertEqual(records(vcf), {"T": "LOW_AF", "A": "LOW_AF"})
        audit = json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())
        self.assertEqual(audit["settings"]["profile"], "within-host")
        self.assertEqual(audit["settings"]["min_af"], 0.1)

    def test_ultra_low_says_plainly_that_one_sample_is_not_enough(self):
        result, vcf = self.call("ultra", "--profile", "ultra-low")
        self.assertEqual(records(vcf), {"T": "PASS", "A": "PASS"})
        text = " ".join(result.stderr.split())
        for expected in ["Profile ultra-low", "recurrent site-specific artefacts",
                         "every variant caller", "replicate libraries or a negative-control"]:
            self.assertIn(expected, text)
        header = vcf.read_text()
        self.assertIn("##minorcall_min_af=0.0025", header)
        self.assertIn("##minorcall_profile=ultra-low", header)
        within, _ = self.call("within2", "--profile", "within-host")
        self.assertNotIn("recurrent", within.stderr)
        help_text = subprocess.run([str(self.binary), "call", "--help"], capture_output=True,
                                   text=True).stdout
        self.assertIn("every caller", " ".join(help_text.split()))

    def test_few_low_af_calls_do_not_trigger_the_crowding_notice(self):
        # Two clean sub-1% alleles are fewer than the three the notice needs (the
        # density rule itself is unit tested in src/noise_floor.rs and src/report.rs).
        directory = self.dir / "sparse"
        ref, bam = make(directory, depth=3000, alt_reads=21, second_alt_reads=20,
                        include_edges=False)
        result, vcf = self.call("sparse", bam=bam, ref=ref)
        self.assertEqual(records(vcf), {"T": "PASS", "A": "PASS"})
        self.assertNotIn("lie below 1%", result.stderr)
        audit = json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())
        by_af = audit["significant_calls_by_af"]
        self.assertEqual(by_af["snv"]["0.5-1%"]["alleles"], 2)
        self.assertGreater(by_af["below_1pct_per_10kb"], 1)


if __name__ == "__main__":
    unittest.main()
