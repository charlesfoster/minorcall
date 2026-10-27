"""Site-to-site variation of the indel error rate, on a synthetic indexed BAM.

Forty 5-base A homopolymers lose one A in 0.05% of reads, except six hotspots
that lose one in 2.5% (about 7 of 300 reads). The pooled homopolymer rate is a
few tenths of a percent, so without a site-to-site term the hotspots look like
significant deletions. The default context model measures the variation from
the sample's own non-variant anchors and calls at most half of them.
"""

import json
import pathlib
import random
import shutil
import subprocess
import tempfile
import unittest

ROOT = pathlib.Path(__file__).resolve().parents[1]
READ, DEPTH, SITES, HOT = 100, 300, 40, 6
SPACING = 400


def _write_fixture(directory):
    rng = random.Random(5)
    length = SPACING * (SITES + 1)
    bases = [rng.choice("ACGT") for _ in range(length)]
    sites = [SPACING * (i + 1) for i in range(SITES)]
    for site in sites:
        # TGAAAAAC: a flanked 5-base A run starting at `site`.
        bases[site - 2:site + 6] = list("TGAAAAAC")
        bases[site - 2:site] = list("TG")
    reference = "".join(bases)
    (directory / "ref.fa").write_text(f">ctg\n{reference}\n")
    hot = set(sites[:HOT])
    reads = []
    for i in range(DEPTH * length // READ):
        start = rng.randrange(0, length - READ + 1)
        seq, cigar, offset = reference[start:start + READ], f"{READ}M", None
        for site in sites:
            # The deletion removes the first A; the anchor is the base before it.
            if start + 10 <= site - 1 < start + READ - 10:
                rate = 0.025 if site in hot else 0.0005
                if rng.random() < rate:
                    offset = site - 1 - start
        if offset is not None:
            seq = seq[:offset + 1] + seq[offset + 2:] + reference[start + READ:start + READ + 1]
            cigar = f"{offset + 1}M1D{READ - offset - 1}M"
        reads.append((start, f"r{i}", seq, cigar))
    reads.sort()
    sam = directory / "reads.sam"
    with sam.open("w") as handle:
        handle.write(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctg\tLN:{length}\n")
        for start, name, seq, cigar in reads:
            handle.write(f"{name}\t0\tctg\t{start + 1}\t60\t{cigar}\t*\t0\t0\t{seq}\t{'?' * len(seq)}\n")
    subprocess.run(["samtools", "sort", "-o", str(directory / "reads.bam"), str(sam)], check=True)
    subprocess.run(["samtools", "index", str(directory / "reads.bam")], check=True)
    return hot


@unittest.skipUnless(shutil.which("samtools"), "samtools is required")
class IndelDispersion(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        subprocess.run(["cargo", "build", "--quiet"], cwd=ROOT, check=True)
        cls.binary = ROOT / "target/debug/minorcall"

    def call(self, directory, name, *extra):
        vcf = directory / f"{name}.vcf"
        result = subprocess.run(
            [str(self.binary), "call", "--reference", str(directory / "ref.fa"),
             "--bam", str(directory / "reads.bam"), "--call-indels", "--output", str(vcf), "-q", *extra],
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        passed = [line.split("\t") for line in vcf.read_text().splitlines()
                  if line and not line.startswith("#") and "VARIANT_TYPE=DEL" in line]
        return [int(f[1]) for f in passed if f[6] == "PASS"], vcf

    def test_hotspot_deletions_are_not_called_once_variation_is_measured(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            hot = _write_fixture(directory)
            near_hot = lambda pos: any(abs(pos - h) <= 2 for h in hot)
            plain, _ = self.call(directory, "plain", "--disable-context-model")
            context, vcf = self.call(directory, "context")
            self.assertGreaterEqual(sum(map(near_hot, plain)), 3, plain)
            self.assertLessEqual(2 * sum(map(near_hot, context)), sum(map(near_hot, plain)), (plain, context))
            audit = json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())["summary"]
            calibration = audit["auto_indel_calibration"]
            self.assertGreater(max(calibration["dispersion"]["deletion"]), 0.1)
            self.assertEqual(len(calibration["dispersion_loci"]), 2)
            off = json.loads(pathlib.Path(str(directory / "plain.vcf") + ".audit.json").read_text())
            self.assertNotIn("dispersion", off["summary"]["auto_indel_calibration"])


if __name__ == "__main__":
    unittest.main()
