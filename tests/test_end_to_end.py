"""Real indexed-BAM-to-VCF checks; requires samtools and bcftools."""

import os
import json
import math
import pathlib
import shutil
import subprocess
import tempfile
import unittest

from make_fixture import finish, make, make_indels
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
                            "--primers", str(directory / "primer-mask.bed"), "--keep-filtered")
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
            self.assertNotIn("\tGT:", self.call(directory, "--keep-filtered").read_text())
            vcf = self.call(directory, "--keep-filtered", "--genotype-min-af", "0.08")
            self.assertEqual(validate(vcf, directory / "ref.fa"), 2)
            self.assertIn("##FORMAT=<ID=GT,", vcf.read_text())
            for row in records(vcf):
                genotype, *_, fraction = row[9].split(":")
                self.assertEqual(genotype == "1", float(fraction) >= 0.08)

    def test_multiallelic_and_default_strand_filter(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            make(directory, alt_reads=20, second_alt_reads=12, alt_one_strand=True, include_edges=False)
            vcf = self.call(directory, "--keep-filtered")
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
                vcf = self.call(directory, "--keep-filtered", "--strand-test", mode, *extra)
                validate(vcf, directory / "ref.fa")
                outcomes[(mode, tuple(extra))] = records(vcf)[0][6]
            self.assertEqual(outcomes[("fisher", ())], "STRAND_BIAS")
            self.assertEqual(outcomes[("sor", ())], "STRAND_BIAS")
            self.assertEqual(outcomes[("both", ())], "STRAND_BIAS")
            self.assertEqual(outcomes[("both", ("--sor-max", "50"))], "PASS")

    def test_literal_dash_sidecar_preserves_reference(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            make(directory, include_edges=False)
            ref = directory / "ref.fa"
            original = ref.read_bytes()
            (directory / "-").symlink_to(ref.name)
            proc = subprocess.run([self.binary, "call", "-r", ref, "-b", directory / "reads.bam",
                                   "-o", "out.vcf", "--audit", "-"], cwd=directory,
                                  capture_output=True, text=True)
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("output path collision", proc.stderr)
            self.assertEqual(ref.read_bytes(), original)

    def test_indels_insertions_deletion_repeat_and_multiallelic(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            fasta, _, reference = make_indels(directory)
            vcf = self.call(directory, "--min-alt-count", "3", "--keep-filtered", indels=True)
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

    def test_divergent_constant_qual_primers_and_control(self):
        """Constant qualities on a >6%-divergent strain keep real variants, mask primer ends, and filter controls."""
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            ref = "".join(["ACGT"[i % 4] for i in range(300)])
            diff_pos = [40 + 6 * k for k in range(15)]  # 15 / 150 bp = 10% divergence
            minor_pos = 73
            primer_err_pos = 25   # inside primer [20, 40)
            ctrl_art_pos = 122

            def alt_base(p):
                return "T" if ref[p] != "T" else "G"

            def make_bam(sub, with_minor=True, with_divergent=True):
                d = directory / sub
                d.mkdir()
                recs = []
                # 60 template reads starting at 0 spanning 0..180 (cover primer [20,40) with template ref)
                for i in range(60):
                    seq = list(ref[:180])
                    if with_divergent and i < 30:
                        for p in diff_pos:
                            seq[p] = alt_base(p)
                    if with_minor and i < 10:
                        seq[minor_pos] = alt_base(minor_pos)
                    if i % 5 == 0:  # 12/60 = 20% balanced-strand artefact in both sample and control
                        seq[ctrl_art_pos] = alt_base(ctrl_art_pos)
                    flag = 16 if i % 2 else 0
                    recs.append(f"t_{i:03d}\t{flag}\tvirus\t1\t60\t180M\t*\t0\t0\t{''.join(seq)}\t{'5' * 180}\n")
                # 40 amplicon reads starting inside primer [20, 40) with false mismatch at primer_err_pos
                for i in range(40):
                    seq = list(ref[20:200])
                    seq[primer_err_pos - 20] = alt_base(primer_err_pos)
                    flag = 16 if i % 2 else 0
                    recs.append(f"p_{i:03d}\t{flag}\tvirus\t21\t60\t180M\t*\t0\t0\t{''.join(seq)}\t{'5' * 180}\n")
                return finish(d, "virus", ref, recs)

            fasta, sample_bam = make_bam("sample", with_minor=True, with_divergent=True)
            _, control_bam = make_bam("control", with_minor=False, with_divergent=False)
            primers = directory / "primers.bed"
            primers.write_text("virus\t20\t40\n")
            vcf = directory / "calls.vcf"
            proc = subprocess.run([
                str(self.binary), "call", "-r", str(fasta), "-b", str(sample_bam),
                "--control", str(control_bam), "--primers", str(primers),
                "-o", str(vcf), "--min-alt-count", "3", "--keep-filtered", "--no-indels", "-q",
            ], capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual(validate(vcf, fasta), len(records(vcf)))
            audit_doc = json.loads(pathlib.Path(str(vcf) + ".audit.json").read_text())
            self.assertEqual(audit_doc["platform"]["base_qualities"], {"kind": "constant", "value": 20})
            by_pos = {int(r[1]): r[6] for r in records(vcf)}
            self.assertEqual(by_pos.get(minor_pos + 1), "PASS", by_pos)
            for p in diff_pos:
                self.assertEqual(by_pos.get(p + 1), "PASS", (p + 1, by_pos))
            self.assertNotIn(primer_err_pos + 1, by_pos)
            self.assertEqual(by_pos.get(ctrl_art_pos + 1), "IN_CONTROL", by_pos)

    def test_reconstruct_and_annotate_smoke(self):
        """End-to-end call -> reconstruct (default outputs, --read-assignments) -> annotate --phase (both modes)."""
        with tempfile.TemporaryDirectory() as name:
            d = pathlib.Path(name)
            # 300 bp CDS at positions 1..300 (ATG + codons + TAA): codon 11 is bases 30..33 ("GGT" = G).
            # 2 SNVs in codon 11 (pos 30 G->A, pos 31 G->C -> "ACT" = T; alone AGT=S and GCT=A -> differs=yes).
            ref = "ATG" + ("GGT" * 98) + "TAA"
            recs = []
            for i in range(60):
                seq = list(ref)
                if i < 42:  # 70% haplotype H1
                    seq[30] = "A"
                    seq[31] = "C"
                    seq[90] = "A"
                flag = 16 if i % 2 else 0
                recs.append(f"r_{i:03d}\t{flag}\tvirus\t1\t60\t{len(ref)}M\t*\t0\t0\t{''.join(seq)}\t{'5' * len(ref)}\n")
            fasta, bam = finish(d, "virus", ref, recs)
            gff = d / "genes.gff3"
            gff.write_text(f"##gff-version 3\nvirus\ttest\tCDS\t1\t{len(ref)}\t.\t+\t0\tID=cds1;gene=G1;protein_id=P1\n")
            vcf = d / "calls.vcf"
            subprocess.run([str(self.binary), "call", "-r", str(fasta), "-b", str(bam), "-o", str(vcf), "-q"], check=True)
            rec_tsv, rec_fa, rec_reads = d / "rec.tsv", d / "rec.fasta", d / "reads.tsv"
            subprocess.run([
                str(self.binary), "reconstruct", "-r", str(fasta), "-b", str(bam), "--vcf", str(vcf),
                "-o", str(rec_tsv), "--read-assignments", str(rec_reads), "-q",
            ], check=True)
            self.assertTrue((d / "rec.split.tsv").exists() and (d / "rec.split.fasta").exists())
            rec_rows = [l.split("\t") for l in rec_tsv.read_text().splitlines()[1:]]
            self.assertEqual(len(rec_rows), 2, rec_rows)
            self.assertGreater(sum(1 for l in rec_fa.read_text().splitlines() if l.startswith(">")), 0)
            assign_lines = rec_reads.read_text().splitlines()
            self.assertIn("\tprimary\tmosaic\tread_group\tpos\tmolecule\n", assign_lines[0] + "\n")
            self.assertEqual(len(assign_lines), 61)
            for mode in ("haplotype", "reconstruct"):
                eff, ann = d / f"eff_{mode}.tsv", d / f"ann_{mode}.vcf"
                # Constant Q20 reads must still phase even when --min-baseq 30 is passed.
                subprocess.run([
                    str(self.binary), "annotate", str(vcf), "-r", str(fasta), "-g", str(gff),
                    "-b", str(bam), "--min-baseq", "30", "--phase", "--phase-mode", mode,
                    "--haplotype-effects", str(eff), "-o", str(ann), "-q",
                ], check=True)
                self.assertIn("MCSQ=", ann.read_text())
                eff_lines = eff.read_text().splitlines()
                self.assertTrue(any(l.endswith("\tyes") for l in eff_lines[1:]), eff_lines)

    def test_consensus_bam_mask_iupac_and_chain_matches_bcftools(self):
        """End-to-end call -> consensus (--bam, --iupac-min-af, --trim-ns, --chain) and bcftools parity."""
        with tempfile.TemporaryDirectory() as name:
            d = pathlib.Path(name)
            ref = "".join(["ACGT"[i % 4] for i in range(200)])
            recs = []
            # Reads cover only 20..180 (leaving 0..20 and 180..200 at 0x depth).
            for i in range(50):
                seq = list(ref[20:180])
                if i < 35:  # 70% alt at ref pos0=50 (G->C) + 30% ref -> IUPAC 'S' at >= 0.2
                    seq[50 - 20] = "C"
                if i < 45:  # 90% alt at ref pos0=90 (G->T) -> 'T'
                    seq[90 - 20] = "T"
                flag = 16 if i % 2 else 0
                recs.append(f"r_{i:03d}\t{flag}\tvirus\t21\t60\t160M\t*\t0\t0\t{''.join(seq)}\t{'F' * 160}\n")
            fasta, bam = finish(d, "virus", ref, recs)
            vcf = d / "calls.vcf"
            subprocess.run([str(self.binary), "call", "-r", str(fasta), "-b", str(bam), "-o", str(vcf), "-q"], check=True)

            outputs = {}
            for th in ("1", "4"):
                fa = d / f"cons_t{th}.fa"
                ch = d / f"cons_t{th}.chain"
                proc = subprocess.run([
                    str(self.binary), "consensus", "-r", str(fasta), "--vcf", str(vcf), "-b", str(bam),
                    "--iupac-min-af", "0.2", "--trim-ns", "-c", str(ch), "-t", th, "-o", str(fa),
                ], capture_output=True, text=True, check=True)
                self.assertIn("Consensus:", proc.stderr)
                self.assertIn("1 IUPAC", proc.stderr)
                outputs[th] = (fa.read_text(), ch.read_text())
            self.assertEqual(outputs["1"], outputs["4"])

            cons_seq = "".join(outputs["1"][0].splitlines()[1:])
            self.assertEqual(len(cons_seq), 160)
            self.assertEqual(cons_seq[50 - 20], "S")
            self.assertEqual(cons_seq[90 - 20], "T")
            self.assertNotIn("N", cons_seq)

            # VCF-only FASTA and UCSC --chain parity against bcftools consensus -c.
            bref = d / "bref.fa"
            bref.write_text(">ctg1\nACGTACGTACGTACGTACGT\n")
            bvcf = d / "bvcf.vcf"
            bvcf.write_text(
                "##fileformat=VCFv4.2\n##contig=<ID=ctg1,length=20>\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                "ctg1\t4\t.\tT\tTAA\t.\tPASS\t.\n"
                "ctg1\t10\t.\tCGT\tC\t.\tPASS\t.\n"
                "ctg1\t16\t.\tT\tA\t.\tPASS\t.\n"
            )
            bvcf_gz = d / "bvcf.vcf.gz"
            subprocess.run(["bcftools", "view", "-Oz", "-o", str(bvcf_gz), str(bvcf)], check=True)
            subprocess.run(["bcftools", "index", str(bvcf_gz)], check=True)
            bcf_fa, bcf_ch = d / "bcf.fa", d / "bcf.chain"
            subprocess.run([
                "bcftools", "consensus", "-f", str(bref), "-c", str(bcf_ch),
                "-o", str(bcf_fa), str(bvcf_gz),
            ], capture_output=True, check=True)
            mc_fa, mc_ch = d / "mc.fa", d / "mc.chain"
            subprocess.run([
                str(self.binary), "consensus", "-r", str(bref), "--vcf", str(bvcf_gz),
                "-c", str(mc_ch), "-o", str(mc_fa), "-q",
            ], check=True)
            self.assertEqual(mc_fa.read_text(), bcf_fa.read_text())
            self.assertEqual(mc_ch.read_text(), bcf_ch.read_text())

            # --prefix renames both FASTA headers and chain qName consistently.
            bcf_p_fa = d / "bcf_p.fa"
            subprocess.run([
                "bcftools", "consensus", "-f", str(bref), "-p", "S1_",
                "-o", str(bcf_p_fa), str(bvcf_gz),
            ], capture_output=True, check=True)
            mc_p_fa, mc_p_ch = d / "mc_p.fa", d / "mc_p.chain"
            subprocess.run([
                str(self.binary), "consensus", "-r", str(bref), "--vcf", str(bvcf_gz),
                "-c", str(mc_p_ch), "--prefix", "S1_", "-o", str(mc_p_fa), "-q",
            ], check=True)
            self.assertEqual(mc_p_fa.read_text(), bcf_p_fa.read_text())
            self.assertIn(" S1_ctg1 ", mc_p_ch.read_text())

            # BAM without base qualities (`*` -> 255) is refused explicitly rather than masking all bases to N.
            (d / "star").mkdir()
            _, star_bam = finish(d / "star", "virus", ref, [
                f"s_0\t0\tvirus\t21\t60\t160M\t*\t0\t0\t{ref[20:180]}\t*\n",
            ])
            star_proc = subprocess.run([
                str(self.binary), "consensus", "-r", str(fasta), "--vcf", str(vcf),
                "-b", str(star_bam), "-o", str(d / "star.fa"), "-q",
            ], capture_output=True, text=True)
            self.assertNotEqual(star_proc.returncode, 0)
            self.assertIn("no base qualities", star_proc.stderr)

    def test_validator_handles_long_read_strand_bias_and_linkx_in_control(self):
        """Semantic validator accepts long-read STRAND_BIAS and LINKX->IN_CONTROL and rejects bogus IN_CONTROL."""
        with tempfile.TemporaryDirectory() as name:
            d = pathlib.Path(name)
            ref_fa = d / "ref.fa"
            ref_fa.write_text(">ctg\n" + ("ACGT" * 25) + "\n")
            vcf = d / "lr.vcf"
            vcf.write_text(
                "##fileformat=VCFv4.5\n"
                "##minorcall_bonferroni_tests=300\n"
                "##minorcall_min_depth=10\n"
                "##minorcall_min_alt_count=2\n"
                "##minorcall_alpha=0.05\n"
                "##minorcall_strand_alpha=0.001\n"
                "##minorcall_min_af=0\n"
                "##minorcall_reads=long\n"
                "##minorcall_controls=1\n"
                "##contig=<ID=ctg,length=100>\n"
                "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n"
                "##INFO=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n"
                "##INFO=<ID=OD,Number=1,Type=Integer,Description=\"OD\">\n"
                "##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n"
                "##INFO=<ID=PERR,Number=A,Type=Float,Description=\"PERR\">\n"
                "##INFO=<ID=PCORR,Number=A,Type=Float,Description=\"PCORR\">\n"
                "##INFO=<ID=PMETHOD,Number=A,Type=String,Description=\"PMETHOD\">\n"
                "##INFO=<ID=SBP,Number=A,Type=Float,Description=\"SBP\">\n"
                "##INFO=<ID=SOR,Number=A,Type=Float,Description=\"SOR\">\n"
                "##INFO=<ID=SAF,Number=A,Type=Integer,Description=\"SAF\">\n"
                "##INFO=<ID=SAR,Number=A,Type=Integer,Description=\"SAR\">\n"
                "##INFO=<ID=MBQ,Number=A,Type=Integer,Description=\"MBQ\">\n"
                "##INFO=<ID=MMQ,Number=A,Type=Integer,Description=\"MMQ\">\n"
                "##INFO=<ID=MAQ,Number=A,Type=Float,Description=\"MAQ\">\n"
                "##INFO=<ID=AS_FILTER,Number=A,Type=String,Description=\"AS_FILTER\">\n"
                "##INFO=<ID=LINKX,Number=1,Type=String,Description=\"LINKX\">\n"
                "##INFO=<ID=LINKXF,Number=1,Type=String,Description=\"LINKXF\">\n"
                "##INFO=<ID=CTRL,Number=1,Type=String,Description=\"CTRL\">\n"
                "##INFO=<ID=CDP,Number=1,Type=Integer,Description=\"CDP\">\n"
                "##INFO=<ID=CAD,Number=A,Type=Integer,Description=\"CAD\">\n"
                "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n"
                "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n"
                "##FORMAT=<ID=OD,Number=1,Type=Integer,Description=\"OD\">\n"
                "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n"
                "##FILTER=<ID=ERROR_TEST,Description=\"err\">\n"
                "##FILTER=<ID=STRAND_BIAS,Description=\"sb. Long reads also: site\">\n"
                "##FILTER=<ID=IN_CONTROL,Description=\"ctrl\">\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
                "ctg\t5\t.\tA\tG\t.\tSTRAND_BIAS\tDP=50;AD=40,10;OD=0;AF=0.2;PERR=1e-6;PCORR=3e-4;PMETHOD=EXACT;SBP=0.05;SOR=1.2;SAF=10;SAR=0;MBQ=25;MMQ=60;MAQ=0.01;AS_FILTER=STRAND_BIAS\tDP:AD:OD:AF\t50:40,10:0:0.2\n"
                "ctg\t20\t.\tT\tC\t.\tIN_CONTROL\tDP=50;AD=45,5;OD=0;AF=0.1;PERR=0.1;PCORR=1;PMETHOD=EXACT;SBP=0.5;SOR=0.5;SAF=3;SAR=2;MBQ=25;MMQ=60;MAQ=0.01;AS_FILTER=IN_CONTROL;LINKX=25:G>T;LINKXF=ERROR_TEST;CTRL=present;CDP=50;CAD=5\tDP:AD:OD:AF\t50:45,5:0:0.1\n"
            )
            self.assertEqual(validate(vcf, ref_fa), 2)

            bad_vcf = d / "bad.vcf"
            bad_vcf.write_text(vcf.read_text().replace("CTRL=present", "CTRL=absent"))
            with self.assertRaises(ValueError):
                validate(bad_vcf, ref_fa)


if __name__ == "__main__":
    unittest.main()
