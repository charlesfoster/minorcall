"""Real indexed-BAM integration fixtures for short-indel calling.

The reads are emitted as SAM and converted with samtools so that the caller
sees real CIGAR operations and BAM auxiliary tags, rather than mocked pileups.
"""

import pathlib
import json
import re
import shutil
import subprocess
import tempfile
import unittest

from validate_minorcall_vcf import validate


ROOT = pathlib.Path(__file__).resolve().parents[1]


def _write_fixture(directory):
    """Create four indel contexts plus a missing-tag control and SNV control."""
    # The A run makes the repeat indel equivalent at several CIGAR placements.
    reference = list("CGTACGTTGCACTGACGATC" * 8)
    reference[132:146] = "A" * 14
    reference = "".join(reference)
    fasta = directory / "ref.fa"
    fasta.write_text(f">ctg\n{reference}\n")
    subprocess.run(["samtools", "faidx", str(fasta)], check=True)

    sam = directory / "reads.sam"
    records = []
    serial = 0

    def add_group(label, start, end, alt_specs=(), missing_tags=False,
                  snv=None, paired_overlap=False):
        """Add 20 ref and 8 alt reads spanning [start,end), with Q40 tags."""
        nonlocal serial
        refseq = reference[start:end]
        specs = [(None, None)] * 12 + list(alt_specs)
        # Keep depth and support stable for all tested events.
        if len(specs) != 20:
            raise AssertionError("each group must contain 12 ref and 8 alternate reads")
        for i, (kind, payload) in enumerate(specs):
            seq = refseq
            cigar = f"{len(refseq)}M"
            if kind == "ins":
                cut, inserted = payload
                offset = cut - start
                seq = refseq[:offset] + inserted + refseq[offset:]
                cigar = f"{offset}M{len(inserted)}I{len(refseq)-offset}M"
            elif kind == "del":
                left, deleted = payload
                offset = left - start
                seq = refseq[:offset] + refseq[offset + len(deleted):]
                cigar = f"{offset}M{len(deleted)}D{len(refseq)-offset-len(deleted)}M"
            elif kind is not None:
                raise AssertionError(kind)
            if snv and i >= 12:
                snv_pos, alternate = snv
                qpos = snv_pos - start
                seq = seq[:qpos] + alternate + seq[qpos + 1:]
            name = f"{label}_{serial:04d}"
            serial += 1
            tags = ""
            if not missing_tags:
                qualities = "I" * len(seq)
                tags = (f"\tBI:Z:{qualities}\tBD:Z:{qualities}"
                        f"\tai:Z:{qualities}\tad:Z:{qualities}")
            else:
                qualities = "I" * len(seq)
            flag = 0
            # Make a pair of overlapping ref observations. Correct callers
            # count the molecule once, despite two alignment records.
            if paired_overlap and i < 2:
                flag = 1 | (64 if i == 0 else 128) | 2
                name = f"{label}_overlap"
            records.append(
                f"{name}\t{flag}\tctg\t{start + 1}\t60\t{cigar}\t*\t0\t0\t"
                f"{seq}\t{qualities}{tags}\n"
            )

    # All event groups have independent reference windows, avoiding unrelated
    # pileup evidence while retaining realistic aligned read lengths.
    add_group("insert", 0, 40, [("ins", (20, "C"))] * 8)
    # Two distinct insertion alleles share one anchor (multiallelic site).
    add_group("multi", 42, 82,
              [("ins", (62, "C"))] * 4 + [("ins", (62, "G"))] * 4)
    # Deletion of one base in a non-repeat context.
    add_group("delete", 84, 124, [("del", (104, reference[104]))] * 8)
    # This insertion is aligned to the right side of an A run; normalized VCF
    # representation should roll left to the run's leftmost equivalent site.
    add_group("homopolymer", 126, len(reference),
              [("ins", (137, "A"))] * 8)
    # Missing BI/BD must not manufacture an indel call.
    add_group("missing", 0, 40, [("ins", (20, "G"))] * 8,
              missing_tags=True)
    # A paired-overlap control around a separate indel; both mates support REF.
    add_group("overlap", 84, 124, [("del", (104, reference[104]))] * 8,
              paired_overlap=True)

    with sam.open("w") as handle:
        handle.write(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctg\tLN:{len(reference)}\n")
        # Coordinate-sort the records in SAM before samtools conversion.
        records.sort(key=lambda row: (int(row.split("\t")[3]), row.split("\t")[0]))
        handle.writelines(records)
    bam = directory / "reads.bam"
    subprocess.run(["samtools", "sort", "-o", str(bam), str(sam)], check=True)
    subprocess.run(["samtools", "index", str(bam)], check=True)
    return fasta, bam, reference


def _write_incomplete_evidence_fixture(directory):
    """Single-end reads in five disjoint 100 bp windows around a 6 bp deletion.

    Each window isolates one way missing or discordant evidence can touch a
    candidate; see test_unscored_molecules_only_flag_alleles_they_could_change.
    """
    import random
    rng = random.Random(11)
    reference = "".join(rng.choice("ACGT") for _ in range(500))
    fasta = directory / "ref.fa"
    fasta.write_text(f">ctg\n{reference}\n")
    subprocess.run(["samtools", "faidx", str(fasta)], check=True)
    records = []

    def add(name, start, deletion, flag=0, tags="BI BD ai ad"):
        window = reference[start:start + 100]
        if deletion:
            window = window[:50] + window[56:]
            cigar = "50M6D44M"
        else:
            cigar = "100M"
        qualities = "I" * len(window)
        tag_text = "".join(f"\t{tag}:Z:{qualities}" for tag in tags.split())
        records.append(
            f"{name}\t{flag}\tctg\t{start + 1}\t60\t{cigar}\t*\t0\t0\t"
            f"{window}\t{qualities}{tag_text}\n"
        )

    for window, (alt, ref, extra) in enumerate([
        (40, 20, "alt_no_ad"),         # 0: one alt molecule lacks ad
        (8, 4, "ref_no_tags"),         # 1: 30 ref molecules lack BI/BD
        (2, 20, "alt_no_ad"),          # 2: unscored alt would reach min-alt-count 3
        (2, 20, None),                 # 3: control without unscored molecules
        (40, 20, "discordant_pair"),   # 4: mates disagree about the deletion
    ]):
        start = 100 * window
        for i in range(alt):
            add(f"w{window}_alt{i}", start, True)
        for i in range(ref):
            add(f"w{window}_ref{i}", start, False)
        if extra == "alt_no_ad":
            add(f"w{window}_noad", start, True, tags="BI BD")
        elif extra == "ref_no_tags":
            for i in range(30):
                add(f"w{window}_notags{i}", start, False, tags="")
        elif extra == "discordant_pair":
            add(f"w{window}_pair", start, True, flag=1 | 2 | 64)
            add(f"w{window}_pair", start, False, flag=1 | 2 | 128)

    sam = directory / "reads.sam"
    records.sort(key=lambda row: (int(row.split("\t")[3]), row.split("\t")[0]))
    sam.write_text(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctg\tLN:{len(reference)}\n"
                   + "".join(records))
    bam = directory / "reads.bam"
    subprocess.run(["samtools", "sort", "-o", str(bam), str(sam)], check=True)
    subprocess.run(["samtools", "index", str(bam)], check=True)
    return fasta, bam


def _write_long_indel_fixture(directory):
    """Reads around deletions beyond the 16 bp ai/ad limit; BI/BD but no ai/ad.

    Window 0: 40 reads with a clonal 24 bp deletion and 20 reference reads.
    Window 1: 40 reads carrying both an 8 bp deletion and a 20 bp deletion.
    Window 2: 30 reads with a 24 bp deletion only 10 bp from the read start.
    """
    import random
    rng = random.Random(23)
    reference = "".join(rng.choice("ACGT") for _ in range(500))
    fasta = directory / "ref.fa"
    fasta.write_text(f">ctg\n{reference}\n")
    subprocess.run(["samtools", "faidx", str(fasta)], check=True)
    records = []

    def add(name, start, plan):
        """plan is a list of (op, length) over reference starting at `start`."""
        seq, cigar, pos = "", "", start
        for op, n in plan:
            if op == "M":
                seq += reference[pos:pos + n]
                pos += n
            else:
                pos += n
            cigar += f"{n}{op}"
        quality = "I" * len(seq)
        records.append(
            f"{name}\t0\tctg\t{start + 1}\t60\t{cigar}\t*\t0\t0\t{seq}\t{quality}"
            f"\tBI:Z:{quality}\tBD:Z:{quality}\n"
        )

    for i in range(40):
        add(f"w0_alt{i}", 0, [("M", 40), ("D", 24), ("M", 36)])
    for i in range(20):
        add(f"w0_ref{i}", 0, [("M", 100)])
    for i in range(40):
        add(f"w1_alt{i}", 150, [("M", 30), ("D", 8), ("M", 22), ("D", 20), ("M", 20)])
    for i in range(20):
        add(f"w1_ref{i}", 150, [("M", 100)])
    for i in range(30):
        add(f"w2_alt{i}", 300, [("M", 10), ("D", 24), ("M", 66)])
    for i in range(20):
        add(f"w2_ref{i}", 300, [("M", 100)])

    sam = directory / "reads.sam"
    records.sort(key=lambda row: (int(row.split("\t")[3]), row.split("\t")[0]))
    sam.write_text(f"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ctg\tLN:{len(reference)}\n"
                   + "".join(records))
    bam = directory / "reads.bam"
    subprocess.run(["samtools", "sort", "-o", str(bam), str(sam)], check=True)
    subprocess.run(["samtools", "index", str(bam)], check=True)
    return fasta, bam


@unittest.skipUnless(shutil.which("samtools"), "samtools is required")
class IndelIntegration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        subprocess.run(["cargo", "build", "--quiet"], cwd=ROOT, check=True)
        cls.binary = ROOT / "target/debug/minorcall"

    def call(self, directory, *extra):
        vcf = directory / "indels.vcf"
        result = subprocess.run(
            [str(self.binary), "--reference", str(directory / "ref.fa"),
             "--bam", str(directory / "reads.bam"), "--output", str(vcf),
             "--call-indels", "--min-alt-count", "3", "--require-indelqual",
             "--require-alnqual", "--no-default-filter", *extra],
            capture_output=True, text=True,
        )
        return result, vcf

    def test_insertions_deletion_repeat_missing_tags_and_multiallelic(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            fasta, _, reference = _write_fixture(directory)
            proc, vcf = self.call(directory)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            rows = [line.split("\t") for line in vcf.read_text().splitlines()
                    if line and not line.startswith("#")]
            self.assertEqual(validate(vcf, fasta), len(rows))
            raw = vcf.read_text()
            for bad in [
                raw.replace("VARIANT_TYPE=INS", "VARIANT_TYPE=DEL", 1),
                raw.replace("RAWPOS=20", "RAWPOS=1", 1),
                raw.replace("MIQ=", "UNDECLARED=", 1),
                raw.replace("\tPASS\t", "\t.\t", 1),
            ]:
                invalid = directory / "invalid.vcf"
                invalid.write_text(bad)
                with self.assertRaises((ValueError, KeyError)):
                    validate(invalid, fasta)
            alleles = {(row[0], int(row[1]), row[3], row[4]) for row in rows}

            # Sequence-level assertions avoid binding tests to INFO spelling.
            self.assertTrue(any(contig == "ctg" and "C" in alt and len(alt) > len(ref)
                                for contig, _, ref, alt in alleles), alleles)
            self.assertTrue(any(contig == "ctg" and len(ref) > len(alt)
                                for contig, _, ref, alt in alleles), alleles)
            # A and G/C insertions at the same event are emitted as separate
            # biallelic records or separate ALT alleles; both sequences occur.
            inserted = set()
            for _, _, ref, alt in alleles:
                if len(alt) > len(ref):
                    inserted.add(alt.replace(ref[0], "", 1))
            self.assertTrue({"C", "G"}.issubset(inserted), alleles)

            # Every literal allele must match the reference at POS, and bcftools
            # must accept and normalize the resulting records when available.
            for contig, pos, ref, _ in alleles:
                self.assertEqual(reference[pos - 1:pos - 1 + len(ref)].upper(), ref.upper())
            if shutil.which("bcftools"):
                normalized = directory / "normalized.vcf"
                subprocess.run(["bcftools", "norm", "-f", str(fasta), "-c", "e",
                                str(vcf), "-Ov", "-o", str(normalized)], check=True)
                self.assertTrue(normalized.exists())
                baseline = subprocess.check_output(["bcftools", "view", "-H", str(vcf)])
                for fmt, suffix in [("z", "vcf.gz"), ("b", "bcf")]:
                    converted = directory / f"indels.{suffix}"
                    subprocess.run(["bcftools", "view", f"-O{fmt}", "-o", str(converted), str(vcf)], check=True)
                    self.assertEqual(baseline, subprocess.check_output(["bcftools", "view", "-H", str(converted)]))

            # A read group with valid CIGAR evidence but no BI/BD cannot
            # support its G insertion candidate.
            self.assertFalse(any(len(alt) > len(ref) and "G" in alt
                                 and int(pos) < 41 for _, pos, ref, alt in alleles))

    def test_parallel_indels_match_single_worker(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            _write_fixture(directory)
            proc, vcf = self.call(directory, "--threads", "1", "--chunk-size", "37")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            expected = vcf.read_text()
            expected_summary = json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())["summary"]
            proc, vcf = self.call(directory, "--threads", "4", "--chunk-size", "37")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(expected, vcf.read_text())
            actual_summary = json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())["summary"]
            self.assertEqual(expected_summary, actual_summary)

    def test_automatic_bi_bd_calibration_is_audited(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            fasta, bam, _ = _write_fixture(directory)
            vcf = directory / "auto.vcf"
            proc = subprocess.run(
                [str(self.binary), "call", "--reference", str(fasta),
                 "--bam", str(bam), "--output", str(vcf), "--call-indels",
                 "--min-alt-count", "3", "--no-default-filter"],
                capture_output=True, text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertGreater(validate(vcf, fasta), 0)
            audit = json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())
            calibration = audit["summary"]["auto_indel_calibration"]
            self.assertIsNotNone(calibration)
            self.assertGreater(calibration["bi_added"], 0)
            self.assertGreater(calibration["bd_added"], 0)
            self.assertTrue(calibration["temporary_output_removed"])
            alignment = audit["summary"]["auto_alignment_preparation"]
            self.assertIsNotNone(alignment)
            self.assertGreater(alignment["ai_added"], 0)
            self.assertEqual(audit["summary"]["missing_indel_alignment_qualities"], 0)

    def test_independent_calibration_adds_tags_and_index(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            fasta, bam, _ = _write_fixture(directory)
            output = directory / "calibrated.bam"
            result = subprocess.run(
                [str(self.binary), "calibrate-indels", "--reference", str(fasta),
                 "--bam", str(bam), "--output", str(output)],
                capture_output=True, text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(output.with_suffix(".bam.bai").is_file())
            calibration = json.loads(pathlib.Path(str(output) + ".calibration.json").read_text())
            self.assertEqual(calibration["method"], "context_homopolymer_base_crossfit_dispersion_v3")
            plain = directory / "plain.bam"
            result = subprocess.run(
                [str(self.binary), "calibrate-indels", "--reference", str(fasta),
                 "--bam", str(bam), "--output", str(plain), "--disable-context-model"],
                capture_output=True, text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            plain_json = json.loads(pathlib.Path(str(plain) + ".calibration.json").read_text())
            self.assertEqual(plain_json["method"], "context_homopolymer_empirical_v1")
            self.assertFalse(calibration["temporary_output_removed"])
            self.assertGreater(calibration["bi_added"], 0)
            records = subprocess.check_output(["samtools", "view", str(output)], text=True)
            missing_group = [line for line in records.splitlines()
                             if line.split("\t")[0].startswith("missing_")]
            self.assertTrue(missing_group)
            self.assertTrue(all("\tBI:Z:" in line and "\tBD:Z:" in line
                                for line in missing_group))
            self.assertTrue(all("\tai:Z:" not in line and "\tad:Z:" not in line
                                for line in missing_group))

    def test_missing_indel_alignment_quality_abstains(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            _write_fixture(directory)
            sam = directory / "reads.sam"
            sam.write_text(re.sub(r"\tai:Z:I+\tad:Z:I+", "", sam.read_text()))
            bam = directory / "reads.bam"
            subprocess.run(["samtools", "sort", "-o", str(bam), str(sam)], check=True)
            pathlib.Path(str(bam) + ".bai").unlink()
            subprocess.run(["samtools", "index", str(bam)], check=True)
            output = directory / "no_alignment_quality.vcf"
            result = subprocess.run(
                [str(self.binary), "call", "--reference", str(directory / "ref.fa"),
                 "--bam", str(bam), "--output", str(output), "--call-indels",
                 "--require-alnqual"],
                capture_output=True, text=True,
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("no usable ai/ad", result.stderr)
            self.assertFalse(output.exists())

    def test_native_alnqual_auto_and_standalone_match(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            fasta, bam, _ = _write_fixture(directory)
            sam = directory / "reads.sam"
            sam.write_text(re.sub(r"\tai:Z:I+\tad:Z:I+", "", sam.read_text()))
            subprocess.run(["samtools", "sort", "-o", str(bam), str(sam)], check=True)
            pathlib.Path(str(bam) + ".bai").unlink()
            subprocess.run(["samtools", "index", str(bam)], check=True)

            auto = directory / "auto.vcf"
            command = [str(self.binary), "call", "--reference", str(fasta),
                       "--bam", str(bam), "--output", str(auto), "--call-indels",
                       "--no-default-filter", "--min-alt-count", "3", "--keep-indelqual"]
            result = subprocess.run(command, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertGreater(validate(auto, fasta), 0)
            auto_audit = json.loads(pathlib.Path(str(auto) + ".audit.json").read_text())
            self.assertIsNotNone(auto_audit["summary"]["auto_alignment_preparation"])
            self.assertGreater(auto_audit["summary"]["auto_alignment_preparation"]["ai_added"], 0)
            self.assertGreater(auto_audit["summary"]["auto_alignment_preparation"]["ad_added"], 0)

            calibrated = directory / "calibrated.bam"
            aligned = directory / "aligned.bam"
            for subcommand, input_bam, output_bam in [
                ("calibrate-indels", bam, calibrated), ("alnqual", calibrated, aligned)
            ]:
                result = subprocess.run(
                    [str(self.binary), subcommand, "--reference", str(fasta),
                     "--bam", str(input_bam), "--output", str(output_bam)],
                    capture_output=True, text=True,
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertTrue(pathlib.Path(str(output_bam) + ".bai").is_file())
            annotation = json.loads(pathlib.Path(str(aligned) + ".alnqual.json").read_text())
            self.assertGreater(annotation["lb_added"], 0)
            self.assertGreater(annotation["ai_added"], 0)
            self.assertGreater(annotation["ad_added"], 0)
            reads = subprocess.check_output(["samtools", "view", str(aligned)], text=True)
            self.assertTrue(any("\tai:Z:" in line for line in reads.splitlines()))
            self.assertTrue(any("\tad:Z:" in line for line in reads.splitlines()))

            prepared = directory / "prepared.vcf"
            result = subprocess.run(
                [str(self.binary), "call", "--reference", str(fasta),
                 "--bam", str(aligned), "--output", str(prepared), "--call-indels",
                 "--no-default-filter", "--min-alt-count", "3",
                 "--require-indelqual", "--require-alnqual"],
                capture_output=True, text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(auto.read_text(), prepared.read_text())

    def test_target_edge_requires_full_padded_ref_span(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            fasta, _, _ = _write_fixture(directory)
            target = directory / "target.bed"
            target.write_text("ctg\t103\t105\n")
            proc, vcf = self.call(directory, "--targets", str(target))
            self.assertEqual(proc.returncode, 0, proc.stderr)
            rows = [row.split("\t") for row in vcf.read_text().splitlines() if row and not row.startswith("#")]
            self.assertEqual([(int(row[1]), row[3], row[4]) for row in rows], [(104, "AC", "A")])
            self.assertEqual(validate(vcf, fasta), 1)
            target.write_text("ctg\t103\t104\n")
            proc, vcf = self.call(directory, "--targets", str(target))
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(validate(vcf, fasta), 0)

    def test_unscored_molecules_only_flag_alleles_they_could_change(self):
        """Unscorable molecules must not mask a deletion they cannot influence.

        A single alt read without ai/ad used to put INDEL_QUALITY_INCOMPLETE on
        every allele at its anchor, hiding a deletion held by 40 scored molecules.
        """
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            fasta, _ = _write_incomplete_evidence_fixture(directory)
            proc, vcf = self.call(directory)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(validate(vcf, fasta), 5)
            by_window = {}
            for line in vcf.read_text().splitlines():
                if line.startswith("#"):
                    continue
                fields = line.split("\t")
                self.assertGreater(len(fields[3]), len(fields[4]), line)
                info = dict(item.split("=", 1) for item in fields[7].split(";"))
                by_window[(int(fields[1]) - 1) // 100] = (fields[6], info)

            # Missing ai/ad on one supporting molecule: scored depth is
            # unchanged and the allele passes, with the exclusion reported.
            filt, info = by_window[0]
            self.assertEqual(filt, "PASS")
            self.assertEqual((info["DP"], info["AD"], info["UNSCORED"]), ("60", "20,40", "1"))
            self.assertAlmostEqual(float(info["AF"]), 40 / 60)

            # 30 reference molecules without BI/BD could contradict the allele
            # enough to remove significance, so PASS must be withheld.
            filt, info = by_window[1]
            self.assertEqual(filt, "INDEL_QUALITY_INCOMPLETE")
            self.assertEqual((info["DP"], info["AD"], info["UNSCORED"]), ("12", "4,8", "30"))

            # Two scored alt reads plus one unscored alt read could reach
            # --min-alt-count 3; the same site without the extra read cannot.
            filt, info = by_window[2]
            self.assertEqual(filt.split(";"), ["INDEL_QUALITY_INCOMPLETE", "LOW_ALT"])
            self.assertEqual(info["UNSCORED"], "1")
            filt, info = by_window[3]
            self.assertEqual(filt, "LOW_ALT")
            self.assertEqual(info["UNSCORED"], "0")

            # A discordant mate pair is one unscored molecule, not site-wide doubt.
            filt, info = by_window[4]
            self.assertEqual(filt, "PASS")
            self.assertEqual((info["DP"], info["AD"], info["UNSCORED"]), ("60", "20,40", "1"))
            audit = json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())["summary"]
            self.assertEqual(audit["incomplete_indel_alleles"], 2)

    def test_terminal_report_is_plain_when_piped_and_quiet_prints_nothing(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            _write_fixture(directory)
            proc, vcf = self.call(directory)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            # Captured stderr is not a terminal: no colour, no live bar, ASCII only.
            self.assertTrue(proc.stderr.isascii(), proc.stderr)
            self.assertNotIn("\x1b", proc.stderr)
            self.assertNotIn("\r", proc.stderr)
            for expected in ["minorcall ", "| indels |", "candidate records", "audit: "]:
                self.assertIn(expected, proc.stderr)
            quiet, _ = self.call(directory, "--quiet")
            self.assertEqual(quiet.returncode, 0)
            self.assertEqual(quiet.stderr, "")
            self.assertEqual(quiet.stdout, "")
            self.assertTrue(vcf.exists())
            # Errors are not suppressed by --quiet.
            failed = subprocess.run(
                [str(self.binary), "call", "--quiet", "--reference", str(directory / "missing.fa"),
                 "--bam", str(directory / "reads.bam")],
                capture_output=True, text=True,
            )
            self.assertNotEqual(failed.returncode, 0)
            self.assertIn("Error", failed.stderr)

    def call_long(self, directory, *extra):
        """Automatic ai/ad preparation, as a user would run it.

        Unless a test sets its own limit, use LoFreq's 16 bp so events of 17+ bp
        exercise the beyond-the-limit paths.
        """
        if "--max-aligned-event" not in extra:
            extra = (*extra, "--max-aligned-event", "16")
        vcf = directory / "long.vcf"
        result = subprocess.run(
            [str(self.binary), "call", "--reference", str(directory / "ref.fa"),
             "--bam", str(directory / "reads.bam"), "--output", str(vcf),
             "--call-indels", "--no-default-filter", *extra],
            capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = []
        for line in vcf.read_text().splitlines():
            if line and not line.startswith("#"):
                f = line.split("\t")
                info = dict(item.split("=", 1) for item in f[7].split(";"))
                rows.append((int(f[1]), f[3], f[4], f[6], info))
        audit = json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())["summary"]
        return result, vcf, rows, audit

    @staticmethod
    def _deletions(rows, window, length):
        return [r for r in rows if 150 * window < r[0] <= 150 * (window + 1)
                and len(r[1]) - len(r[2]) == length]

    def test_long_indels_are_scored_from_cigar_but_labelled(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            fasta, _ = _write_long_indel_fixture(directory)
            result, vcf, rows, audit = self.call_long(directory)
            self.assertEqual(validate(vcf, fasta), len(rows))
            # Clonal 24 bp deletion: statistically strong, but never PASS
            # without alignment quality, and MIAQ says so.
            (_, _, _, filt, info), = self._deletions(rows, 0, 24)
            self.assertEqual(filt, "NO_ALIGNMENT_QUALITY")
            self.assertEqual((info["DP"], info["AD"], info["MIAQ"]), ("60", "20,40", "."))
            self.assertGreaterEqual(audit["cigar_only_indel_alleles"], 1)
            self.assertGreaterEqual(audit["cigar_only_review_alleles"], 1)
            self.assertIn("NO_ALIGNMENT_QUALITY", result.stderr)

            # Opt in: the statistical filters alone decide.
            _, vcf, rows, _ = self.call_long(directory, "--long-indels", "pass")
            (_, _, _, filt, info), = self._deletions(rows, 0, 24)
            self.assertEqual((filt, info["MIAQ"]), ("PASS", "."))

            # Off: no record, and the abstention is audited at its true size.
            result, _, rows, audit = self.call_long(directory, "--long-indels", "off")
            self.assertEqual(self._deletions(rows, 0, 24), [])
            events = {(e["anchor"] - 1) // 150: e for e in audit["abstained_indel_events"]}
            self.assertEqual((events[0]["kind"], events[0]["length"], events[0]["molecules"]),
                             ("DEL", 24, 40))
            self.assertEqual(events[0]["eligible_molecules"], 60)
            self.assertIn("uncalled", result.stderr)

    def test_mixed_read_keeps_its_short_event_score(self):
        """A 20 bp deletion on the same read used to withhold the whole ad tag."""
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            _write_long_indel_fixture(directory)
            for policy in ("off", "label"):
                _, _, rows, _ = self.call_long(directory, "--long-indels", policy)
                (_, _, _, filt, info), = self._deletions(rows, 1, 8)
                self.assertEqual(filt, "PASS", policy)
                self.assertEqual((info["DP"], info["AD"]), ("60", "20,40"), policy)
                self.assertNotEqual(info["MIAQ"], ".")
            _, _, rows, _ = self.call_long(directory, "--long-indels", "off")
            self.assertEqual(self._deletions(rows, 1, 20), [])

    def test_long_event_without_long_flanks_stays_unscored_but_audited(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            _write_long_indel_fixture(directory)
            _, _, rows, audit = self.call_long(directory)
            self.assertEqual(self._deletions(rows, 2, 24), [])
            events = [e for e in audit["abstained_indel_events"]
                      if 300 < e["anchor"] <= 450]
            self.assertEqual([(e["length"], e["molecules"], e["reason"]) for e in events],
                             [(24, 30, "missing_ai_ad")])

    def test_default_scores_long_indels_with_real_alignment_quality(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            _write_long_indel_fixture(directory)
            vcf = directory / "default.vcf"
            subprocess.run(
                [str(self.binary), "call", "--reference", str(directory / "ref.fa"),
                 "--bam", str(directory / "reads.bam"), "--output", str(vcf),
                 "--call-indels", "--no-default-filter", "-q"], check=True)
            rows = []
            for line in vcf.read_text().splitlines():
                if line and not line.startswith("#"):
                    f = line.split("\t")
                    rows.append((int(f[1]), f[3], f[4], f[6],
                                 dict(i.split("=", 1) for i in f[7].split(";"))))
            (_, _, _, filt, info), = self._deletions(rows, 0, 24)
            self.assertEqual(filt, "PASS")
            self.assertNotEqual(info["MIAQ"], ".")

    def test_raised_max_aligned_event_scores_long_deletion_with_ai_ad(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            fasta, _ = _write_long_indel_fixture(directory)
            _, vcf, rows, audit = self.call_long(directory, "--max-aligned-event", "30")
            self.assertEqual(validate(vcf, fasta), len(rows))
            (_, _, _, filt, info), = self._deletions(rows, 0, 24)
            self.assertEqual(filt, "PASS")
            self.assertNotEqual(info["MIAQ"], ".")
            self.assertEqual(audit["cigar_only_indel_alleles"], 0)
            # It is also an input error to exceed the largest callable indel.
            failed = subprocess.run(
                [str(self.binary), "call", "--reference", str(directory / "ref.fa"),
                 "--bam", str(directory / "reads.bam"), "--call-indels",
                 "--max-indel-len", "20", "--max-aligned-event", "30"],
                capture_output=True, text=True,
            )
            self.assertNotEqual(failed.returncode, 0)

    def test_overlapping_mates_do_not_skew_the_strand_of_reference_molecules(self):
        """Mate choice must not depend on which mate sees more of the flank."""
        import random
        rng = random.Random(3)
        reference = "".join(rng.choice("ACGT") for _ in range(300))
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            (directory / "ref.fa").write_text(f">ctg\n{reference}\n")
            subprocess.run(["samtools", "faidx", str(directory / "ref.fa")], check=True)
            lines = ["@HD\tVN:1.6\tSO:coordinate", f"@SQ\tSN:ctg\tLN:{len(reference)}"]
            rows = []

            def mate(name, flag, start, plan, quality):
                seq, cigar, pos = "", "", start
                for op, n in plan:
                    if op == "M":
                        seq += reference[pos:pos + n]
                    pos += n
                    cigar += f"{n}{op}"
                q = quality * len(seq)
                rows.append((start, f"{name}\t{flag}\tctg\t{start + 1}\t60\t{cigar}\t=\t1\t0\t"
                                    f"{seq}\t{'I' * len(seq)}\tBI:Z:{q}\tBD:Z:{q}\tai:Z:{q}\tad:Z:{q}"))

            # The forward mate A has the lower error (Q40 against Q35). The reverse
            # mate B starts later and ends later, so it sees more of the right flank.
            for i in range(25):
                mate(f"ref{i}", 99, 0, [("M", 100)], "I")
                mate(f"ref{i}", 147, 30, [("M", 100)], "D")
                mate(f"alt{i}", 99, 0, [("M", 50), ("D", 6), ("M", 44)], "I")
                mate(f"alt{i}", 147, 30, [("M", 20), ("D", 6), ("M", 74)], "D")
            rows.sort()
            (directory / "reads.sam").write_text("\n".join(lines + [r[1] for r in rows]) + "\n")
            subprocess.run(["samtools", "sort", "-o", str(directory / "reads.bam"),
                            str(directory / "reads.sam")], check=True)
            subprocess.run(["samtools", "index", str(directory / "reads.bam")], check=True)
            proc, vcf = self.call(directory)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            records = [l.split("\t") for l in vcf.read_text().splitlines()
                       if l and not l.startswith("#") and len(l.split("\t")[3]) > 1]
            self.assertEqual(len(records), 1, records)
            info = dict(i.split("=", 1) for i in records[0][7].split(";"))
            # Reference and alternate molecules both take the forward mate.
            self.assertEqual((info["DP"], info["AD"], info["SAF"], info["SAR"]),
                             ("50", "25,25", "25", "0"))
            self.assertEqual(records[0][6], "PASS", records[0][7])

    def test_reads_ending_at_indel_anchor_are_not_reference_depth(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            _, bam, reference = _write_fixture(directory)
            with (directory / "reads.sam").open("a") as handle:
                for i in range(10):
                    seq = reference[15:20]
                    qualities = "I" * len(seq)
                    handle.write(
                        f"terminal_{i}\t0\tctg\t16\t60\t5M\t*\t0\t0\t{seq}\t{qualities}"
                        f"\tBI:Z:{qualities}\tBD:Z:{qualities}\n"
                    )
            subprocess.run(["samtools", "sort", "-o", str(bam), str(directory / "reads.sam")], check=True)
            pathlib.Path(str(bam) + ".bai").unlink()
            subprocess.run(["samtools", "index", str(bam)], check=True)
            proc, vcf = self.call(directory)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            records = [row.split("\t") for row in vcf.read_text().splitlines()
                       if row and not row.startswith("#")]
            insertion = next(row for row in records if row[1] == "19" and row[4] == "TC")
            self.assertIn("DP=20;AD=12,8", insertion[7])


if __name__ == "__main__":
    unittest.main()
