"""Context-aware substitution error model, on a synthetic indexed BAM.

Every base is Q30 and wrong 1e-3 of the time, except the middle base of a GGC
trimer, which is read as T 1.2% of the time. A handful of T reads at a GGC site
is therefore expected noise, while the same count elsewhere is not.
"""

import json
import pathlib
import random
import shutil
import subprocess
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
LENGTH, READ, DEPTH = 4000, 100, 300
MOTIF_SITE = 2150        # zero-based, middle G of a GGC
PLAIN_SITE = 3100        # a C that no GGC motif touches
TRUE_SITE = 3400         # real variant, 10% of reads
NOISE_READS = 8


def _write_fixture(directory):
    rng = random.Random(11)
    bases = [rng.choice("ACGT") for _ in range(LENGTH)]
    # Make sure no accidental GGC sits next to the sites under test.
    for site in (MOTIF_SITE, PLAIN_SITE, TRUE_SITE):
        bases[site - 3:site + 4] = list("ATAAATA")
    bases[MOTIF_SITE - 1:MOTIF_SITE + 2] = list("GGC")
    bases[PLAIN_SITE] = "C"
    reference = "".join(bases)
    (directory / "ref.fa").write_text(f">ctg\n{reference}\n")
    motif = {i for i in range(1, LENGTH - 1) if reference[i - 1:i + 2] == "GGC"}
    assert len(motif) > 30, len(motif)
    other = lambda b: rng.choice([x for x in "ACGT" if x != b])
    forced = {MOTIF_SITE: ("T", NOISE_READS), PLAIN_SITE: ("T", NOISE_READS),
              TRUE_SITE: ("T" if reference[TRUE_SITE] != "T" else "A", DEPTH // 10)}
    placed = {site: 0 for site in forced}
    reads = []
    for i in range(DEPTH * LENGTH // READ):
        start = rng.randrange(0, LENGTH - READ + 1)
        seq = list(reference[start:start + READ])
        for offset in range(READ):
            site = start + offset
            if site in forced:
                continue
            if site in motif:
                if rng.random() < 0.012:
                    seq[offset] = "T"
            elif rng.random() < 1e-3:
                seq[offset] = other(seq[offset])
        for site, (alt, wanted) in forced.items():
            if start <= site < start + READ and placed[site] < wanted and rng.random() < 0.5:
                seq[site - start] = alt
                placed[site] += 1
        reads.append((start, f"r{i}", "".join(seq)))
    assert all(placed[s] == forced[s][1] for s in forced), placed
    reads.sort()
    sam = directory / "reads.sam"
    with sam.open("w") as handle:
        handle.write(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctg\tLN:{LENGTH}\n")
        for start, name, seq in reads:
            handle.write(f"{name}\t0\tctg\t{start + 1}\t60\t{READ}M\t*\t0\t0\t{seq}\t{'?' * READ}\n")
    subprocess.run(["samtools", "sort", "-o", str(directory / "reads.bam"), str(sam)], check=True)
    subprocess.run(["samtools", "index", str(directory / "reads.bam")], check=True)


@unittest.skipUnless(shutil.which("samtools"), "samtools is required")
class SnvContextModel(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        subprocess.run(["cargo", "build", "--quiet"], cwd=ROOT, check=True)
        cls.binary = ROOT / "target/debug/minorcall"

    def call(self, directory, model):
        vcf = directory / f"{model}.vcf"
        result = subprocess.run(
            [str(self.binary), "call", "--reference", str(directory / "ref.fa"),
             "--bam", str(directory / "reads.bam"), "--output", str(vcf), "-q",
             "--snv-model", model],
            capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        positions = [int(line.split("\t")[1]) - 1 for line in vcf.read_text().splitlines()
                     if line and not line.startswith("#")]
        audit = json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())["summary"]
        return positions, audit

    def test_motif_noise_is_explained_by_context_but_not_by_calibration(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            _write_fixture(directory)
            calibrated, audit = self.call(directory, "calibrated")
            self.assertNotIn("snv_context_model", audit)
            # One error rate per quality hides the motif: its noise looks real.
            self.assertIn(MOTIF_SITE, calibrated)
            self.assertIn(PLAIN_SITE, calibrated)
            self.assertIn(TRUE_SITE, calibrated)
            context, audit = self.call(directory, "context")
            self.assertIn(TRUE_SITE, context)
            self.assertNotIn(MOTIF_SITE, context)
            # Eight T reads where no context explains them are still a call, and
            # the context model removes calls rather than adding any.
            self.assertTrue(set(context) <= set(calibrated), (context, calibrated))
            self.assertLess(len(context), len(calibrated))
            self.assertIn(PLAIN_SITE, context)
            model = audit["snv_context_model"]
            self.assertTrue(model["context_used"], model)
            self.assertGreater(model["heldout_loglik_gain"], 0)
            names = {f["name"]: f for f in model["factors"]}
            self.assertTrue(names["trimer_alt"]["used"], model)
            self.assertGreater(names["trimer_alt"]["multiplier_max"], 3)
            self.assertEqual(audit["snv_calibration"]["observed_over_nominal"] > 0, True)

    def test_nominal_mode_flag_matches_legacy_option(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            _write_fixture(directory)
            legacy = subprocess.run(
                [str(self.binary), "call", "--reference", str(directory / "ref.fa"),
                 "--bam", str(directory / "reads.bam"), "--output", str(directory / "legacy.vcf"),
                 "-q", "--no-snv-calibration"], capture_output=True, text=True)
            self.assertEqual(legacy.returncode, 0, legacy.stderr)
            nominal, audit = self.call(directory, "nominal")
            self.assertIsNone(audit["snv_calibration"])
            self.assertEqual(nominal, [int(l.split("\t")[1]) - 1
                                       for l in (directory / "legacy.vcf").read_text().splitlines()
                                       if l and not l.startswith("#")])

    def run_cli(self, directory, *extra):
        vcf = directory / "cli.vcf"
        result = subprocess.run(
            [str(self.binary), "call", "--reference", str(directory / "ref.fa"),
             "--bam", str(directory / "reads.bam"), "--output", str(vcf), *extra],
            capture_output=True, text=True)
        return result, vcf

    def test_context_is_the_default_and_can_be_disabled(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            _write_fixture(directory)
            positions = lambda vcf: [int(l.split("\t")[1]) - 1 for l in vcf.read_text().splitlines()
                                     if l and not l.startswith("#")]
            default, vcf = self.run_cli(directory, "-q")
            self.assertEqual(default.returncode, 0, default.stderr)
            audit = json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())["summary"]
            self.assertIn("snv_context_model", audit)
            self.assertNotIn(MOTIF_SITE, positions(vcf))
            same, vcf2 = self.run_cli(directory, "-q", "--snv-model", "context")
            self.assertEqual(positions(vcf2), positions(vcf))
            # --disable-context-model restores the calibrated model.
            off, vcf3 = self.run_cli(directory, "-q", "--disable-context-model")
            self.assertEqual(off.returncode, 0, off.stderr)
            audit = json.loads(pathlib.Path(str(vcf3) + ".audit.json").read_text())["summary"]
            self.assertNotIn("snv_context_model", audit)
            self.assertIn(MOTIF_SITE, positions(vcf3))
            # It cannot be combined with an explicit model choice.
            both, _ = self.run_cli(directory, "-q", "--disable-context-model", "--snv-model", "context")
            self.assertNotEqual(both.returncode, 0)
            self.assertIn("cannot be used with", both.stderr)

    def test_independence_filter_warns_that_it_assumes_sheared_libraries(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            _write_fixture(directory)
            warned, _ = self.run_cli(directory, "--artifact-filters", "independence")
            self.assertEqual(warned.returncode, 0, warned.stderr)
            self.assertIn("independence assumes sheared libraries", warned.stderr)
            self.assertIn("Amplicon libraries", warned.stderr)
            # No warning without the filter, or when quiet.
            plain, _ = self.run_cli(directory)
            self.assertNotIn("sheared", plain.stderr)
            quiet, _ = self.run_cli(directory, "-q", "--artifact-filters", "independence")
            self.assertEqual(quiet.stderr, "")
            other, _ = self.run_cli(directory, "--artifact-filters", "read-position")
            self.assertNotIn("sheared", other.stderr)


if __name__ == "__main__":
    unittest.main()
