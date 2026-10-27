"""Sample-calibrated substitution error rates, on a synthetic indexed BAM.

Every base is labelled Q40 (nominal error 1e-4) but is really wrong 1e-3 of the
time, so a caller that trusts the label sees a few noise reads as significant.
"""

import json
import pathlib
import random
import shutil
import subprocess
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
LENGTH, READ, DEPTH = 3000, 100, 200
TRUE_SITE, NOISE_SITE = 800, 1500        # zero-based
TRUE_ALT_READS, NOISE_ALT_READS = 20, 3


def _write_fixture(directory):
    rng = random.Random(5)
    reference = "".join(rng.choice("ACGT") for _ in range(LENGTH))
    (directory / "ref.fa").write_text(f">ctg\n{reference}\n")
    other = lambda b: rng.choice([x for x in "ACGT" if x != b])
    forced = {TRUE_SITE: TRUE_ALT_READS, NOISE_SITE: NOISE_ALT_READS}
    alt = {site: other(reference[site]) for site in forced}     # one allele per site
    placed = {site: 0 for site in forced}
    reads = []
    for i in range(DEPTH * LENGTH // READ):
        start = rng.randrange(0, LENGTH - READ + 1)
        seq = list(reference[start:start + READ])
        for offset in range(READ):
            site = start + offset
            if site in forced:
                continue
            if rng.random() < 1e-3:                    # real error rate: Q30
                seq[offset] = other(seq[offset])
        for site, wanted in forced.items():
            if start <= site < start + READ and placed[site] < wanted and rng.random() < 0.5:
                seq[site - start] = alt[site]
                placed[site] += 1
        reads.append((start, f"r{i}", "".join(seq)))
    assert placed == forced, placed
    reads.sort()
    sam = directory / "reads.sam"
    with sam.open("w") as handle:
        handle.write(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctg\tLN:{LENGTH}\n")
        for start, name, seq in reads:
            handle.write(f"{name}\t0\tctg\t{start + 1}\t60\t{READ}M\t*\t0\t0\t{seq}\t{'I' * READ}\n")
    subprocess.run(["samtools", "sort", "-o", str(directory / "reads.bam"), str(sam)], check=True)
    subprocess.run(["samtools", "index", str(directory / "reads.bam")], check=True)


@unittest.skipUnless(shutil.which("samtools"), "samtools is required")
class SnvCalibration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        subprocess.run(["cargo", "build", "--quiet"], cwd=ROOT, check=True)
        cls.binary = ROOT / "target/debug/minorcall"

    def call(self, directory, *extra):
        vcf = directory / "out.vcf"
        result = subprocess.run(
            [str(self.binary), "call", "--reference", str(directory / "ref.fa"),
             "--bam", str(directory / "reads.bam"), "--output", str(vcf), "-q", *extra],
            capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        positions = [int(line.split("\t")[1]) - 1 for line in vcf.read_text().splitlines()
                     if line and not line.startswith("#")]
        audit = json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())["summary"]
        return positions, audit

    def test_overconfident_qualities_do_not_create_calls(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            _write_fixture(directory)
            # Trusting the Q40 label, three noise reads look significant.
            nominal, audit = self.call(directory, "--no-snv-calibration")
            self.assertIn(NOISE_SITE, nominal)
            self.assertIn(TRUE_SITE, nominal)
            self.assertIsNone(audit["snv_calibration"])
            # Learning the sample's real error rate removes the noise call and
            # keeps the 10% variant.
            calibrated, audit = self.call(directory)
            self.assertEqual(calibrated, [TRUE_SITE])
            summary = audit["snv_calibration"]
            self.assertGreater(summary["training_sites"], LENGTH * 0.9)
            self.assertGreaterEqual(summary["excluded_variant_like_sites"], 1)
            # Q40 bases are wrong about 1e-3 of the time: ~10x the nominal rate.
            self.assertTrue(5 < summary["observed_over_nominal"] < 20, summary)
            row = next(r for r in summary["quality_rows"] if r["quality"] == 40)
            self.assertTrue(5e-4 < row["observed_error"] < 2e-3, row)


if __name__ == "__main__":
    unittest.main()
