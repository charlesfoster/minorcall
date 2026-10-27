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
                        ("PCORR", "A", "Float"), ("PMETHOD", "A", "String"),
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
            info = "DP=10;AD=9,1;OD=0;AF=0.1;PERR=0.1;PCORR=0.9;PMETHOD=EXACT;SBP=1;SAF=1;SAR=0;MBQ=40;MMQ=60;MAQ=30;SOR=1.2;AS_FILTER=PASS"
            valid = f"v\t2\t.\tC\tT\t.\tPASS\t{info}\tDP:AD:OD:AF\t10:9,1:0:0.1\n"
            vcf.write_text(header + valid)
            self.assertEqual(validate(vcf, reference), 1)
            vcf.write_text(header + valid.replace("\tC\tT", "\tA\tT"))
            with self.assertRaises(ValueError):
                validate(vcf, reference)
            vcf.write_text(header + valid.replace("AD=9,1", "AD=8,1"))
            with self.assertRaises(ValueError):
                validate(vcf, reference)
            vcf.write_text(header.replace("ID=AF,Number=A", "ID=AF,Number=1") + valid)
            with self.assertRaises(ValueError):
                validate(vcf, reference)
            vcf.write_text(header + valid.replace("\tPASS\t", "\t.\t"))
            with self.assertRaises(ValueError):
                validate(vcf, reference)


if __name__ == "__main__":
    unittest.main()
