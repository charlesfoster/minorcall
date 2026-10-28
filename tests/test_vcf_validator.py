import pathlib
import tempfile
import unittest

from validate_minorcall_vcf import validate


class SemanticValidation(unittest.TestCase):
    def test_rejects_wrong_ref_and_depth(self):
        root = pathlib.Path(__file__).parent
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            reference = directory / "ref.fa"
            reference.write_text(">v\nACG\n")
            vcf = directory / "x.vcf"
            header = (
                "##fileformat=VCFv4.5\n"
                "##minorcall_bonferroni_tests=9\n"
                "##minorcall_min_depth=1\n"
                "##minorcall_min_alt_count=1\n"
                "##minorcall_alpha=1\n"
                "##minorcall_strand_alpha=0.001\n"
                "##contig=<ID=v,length=3>\n"
                + "".join(
                    f'##INFO=<ID={x},Number={n},Type={t},Description="x">\n'
                    for x, n, t in [
                        ("DP", "1", "Integer"), ("AD", "R", "Integer"),
                        ("OD", "1", "Integer"),
                        ("AF", "A", "Float"), ("PERR", "A", "Float"),
                        ("PCORR", "A", "Float"), ("LPERR", "A", "Float"), ("PMETHOD", "A", "String"),
                        ("SBP", "A", "Float"), ("SAF", "A", "Integer"),
                        ("SAR", "A", "Integer"), ("MBQ", "A", "Float"), ("SOR", "A", "Float"),
                        ("MMQ", "A", "Float"), ("MAQ", "A", "Float"),
                        ("AS_FILTER", "A", "String"),
                    ]
                )
                + "".join(
                    f'##FORMAT=<ID={x},Number={n},Type={t},Description="x">\n'
                    for x, n, t in [("DP", "1", "Integer"), ("AD", "R", "Integer"), ("OD", "1", "Integer"), ("AF", "A", "Float")]
                )
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            )
            info = "DP=10;AD=9,1;OD=0;AF=0.1;PERR=0.1;PCORR=0.9;LPERR=1.5;PMETHOD=EXACT;SBP=1;SAF=1;SAR=0;MBQ=40;MMQ=60;MAQ=30;SOR=1.2;AS_FILTER=PASS"
            valid = f"v\t2\t.\tC\tT\t.\tPASS\t{info}\tDP:AD:OD:AF\t10:9,1:0:0.1\n"
            vcf.write_text(header + valid)
            self.assertEqual(validate(vcf, reference), 1)
            vcf.write_text(header + valid.replace("\tC\tT", "\tA\tT"))
            with self.assertRaises(ValueError):
                validate(vcf, reference)
            vcf.write_text(header + valid.replace("AD=9,1", "AD=8,1"))
            with self.assertRaises(ValueError):
                validate(vcf, reference)
            # LPERR is unfloored, so it cannot be less significant than PERR.
            vcf.write_text(header + valid.replace("LPERR=1.5", "LPERR=0.5"))
            with self.assertRaises(ValueError):
                validate(vcf, reference)
            # A declared allele-fraction floor requires LOW_AF below it and forbids it elsewhere.
            floored = header.replace("##minorcall_alpha=1\n", "##minorcall_alpha=1\n##minorcall_min_af=0.2\n") \
                .replace("#CHROM", '##FILTER=<ID=LOW_AF,Description="x">\n#CHROM')
            low = valid.replace("\tPASS\t", "\tLOW_AF\t").replace("AS_FILTER=PASS", "AS_FILTER=LOW_AF")
            vcf.write_text(floored + low)
            self.assertEqual(validate(vcf, reference), 1)
            vcf.write_text(floored + valid)
            with self.assertRaises(ValueError):
                validate(vcf, reference)
            vcf.write_text(header.replace("#CHROM", '##FILTER=<ID=LOW_AF,Description="x">\n#CHROM') + low)
            with self.assertRaises(ValueError):
                validate(vcf, reference)
            vcf.write_text(header.replace("ID=AF,Number=A", "ID=AF,Number=1") + valid)
            with self.assertRaises(ValueError):
                validate(vcf, reference)
            vcf.write_text(header + valid.replace("\tPASS\t", "\t.\t"))
            with self.assertRaises(ValueError):
                validate(vcf, reference)

    def test_artefact_filters_must_match_their_evidence(self):
        with tempfile.TemporaryDirectory() as name:
            directory = pathlib.Path(name)
            reference = directory / "ref.fa"
            reference.write_text(">v\nACG\n")
            declared = [("SOR", "A", "Float"), ("NFRAG", "A", "Integer"), ("FRAGP", "A", "Float"),
                        ("ENDD", "A", "Float"), ("ENDB", "A", "Float"), ("ENDP", "A", "Float")]
            header = (
                "##fileformat=VCFv4.5\n##minorcall_bonferroni_tests=9\n"
                "##minorcall_min_depth=1\n##minorcall_min_alt_count=1\n##minorcall_alpha=1\n"
                "##minorcall_strand_alpha=0.001\n##minorcall_strand_test=both\n"
                "##minorcall_sor_max=3\n##minorcall_independence_alpha=0.001\n"
                "##minorcall_position_alpha=0.001\n##minorcall_position_ratio=0.5\n"
                "##contig=<ID=v,length=3>\n"
                + "".join(
                    f'##INFO=<ID={x},Number={n},Type={t},Description="x">\n'
                    for x, n, t in [
                        ("DP", "1", "Integer"), ("AD", "R", "Integer"), ("OD", "1", "Integer"),
                        ("AF", "A", "Float"), ("PERR", "A", "Float"), ("PCORR", "A", "Float"),
                        ("PMETHOD", "A", "String"), ("SBP", "A", "Float"), ("SAF", "A", "Integer"),
                        ("SAR", "A", "Integer"), ("MBQ", "A", "Float"), ("MMQ", "A", "Float"),
                        ("MAQ", "A", "Float"), ("AS_FILTER", "A", "String"),
                    ] + declared
                )
                + "".join(
                    f'##FORMAT=<ID={x},Number={n},Type={t},Description="x">\n'
                    for x, n, t in [("DP", "1", "Integer"), ("AD", "R", "Integer"),
                                    ("OD", "1", "Integer"), ("AF", "A", "Float")]
                )
                + "".join(f'##FILTER=<ID={f},Description="x">\n' for f in
                          ["STRAND_BIAS", "LOW_INDEPENDENT_SUPPORT", "READ_POSITION_BIAS"])
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            )

            def record(filt, sbp="1", sor="1.2", fragp="0.5", endp="0.5", endd="30"):
                info = (f"DP=10;AD=9,1;OD=0;AF=0.1;PERR=0.1;PCORR=0.9;PMETHOD=EXACT;SBP={sbp};"
                        f"SAF=1;SAR=0;MBQ=40;MMQ=60;MAQ=30;SOR={sor};NFRAG=1;FRAGP={fragp};"
                        f"ENDD={endd};ENDB=30;ENDP={endp};AS_FILTER={filt.replace(';', '&')}")
                return f"v\t2\t.\tC\tT\t.\t{filt}\t{info}\tDP:AD:OD:AF\t10:9,1:0:0.1\n"

            def check(text):
                (directory / "x.vcf").write_text(header + text)
                return validate(directory / "x.vcf", reference)

            self.assertEqual(check(record("PASS")), 1)
            self.assertEqual(check(record("LOW_INDEPENDENT_SUPPORT", fragp="0.0005")), 1)
            self.assertEqual(check(record("READ_POSITION_BIAS", endp="0.0005", endd="5")), 1)
            # A strong p-value alone does not trigger the position filter without the effect size.
            self.assertEqual(check(record("PASS", endp="0.0005", endd="20")), 1)
            for bad in [record("LOW_INDEPENDENT_SUPPORT"), record("PASS", fragp="0.0005"),
                        record("READ_POSITION_BIAS", endp="0.0005", endd="20"),
                        record("PASS", endp="0.0005", endd="5")]:
                with self.assertRaises(ValueError):
                    check(bad)
            # With strand-test both, a significant Fisher p-value needs a large SOR too.
            self.assertEqual(check(record("PASS", sbp="0.0001", sor="1.2")), 1)
            self.assertEqual(check(record("STRAND_BIAS", sbp="0.0001", sor="5")), 1)
            with self.assertRaises(ValueError):
                check(record("STRAND_BIAS", sbp="0.0001", sor="1.2"))


if __name__ == "__main__":
    unittest.main()
