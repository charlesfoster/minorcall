#!/usr/bin/env python3
"""Reference-aware semantic validator for minorcall VCF, beyond parser acceptance."""

import argparse
import math
import pathlib
import re
import sys


def read_fasta(path):
    result = {}
    current = None
    for line in pathlib.Path(path).read_text().splitlines():
        if line.startswith(">"):
            current = line[1:].split()[0]
            result[current] = ""
        else:
            result[current] += line.strip().upper()
    return result


def parse_info(text):
    result = {}
    for item in text.split(";"):
        key, value = item.split("=", 1)
        if key in result:
            raise ValueError(f"duplicate INFO {key}")
        result[key] = value.split(",")
    return result


def validate(path, reference):
    fasta = read_fasta(reference)
    lines = pathlib.Path(path).read_text().splitlines()
    if not lines or lines[0] != "##fileformat=VCFv4.5":
        raise ValueError("missing first-line VCFv4.5 declaration")
    ntests = None
    settings = {}
    contigs = {}
    declarations = {}
    header = None
    records = 0
    previous = None
    for line in lines[1:]:
        if line.startswith("##minorcall_bonferroni_tests="):
            ntests = int(line.split("=", 1)[1])
        elif line.startswith("##minorcall_"):
            key, value = line[2:].split("=", 1)
            settings[key] = value
        elif line.startswith("##contig=<"):
            match = re.fullmatch(r"##contig=<ID=([^,<>]+),length=(\d+)>", line)
            if not match:
                raise ValueError("malformed contig line")
            contigs[match[1]] = int(match[2])
        elif line.startswith(("##INFO=<", "##FORMAT=<", "##FILTER=<")):
            if not re.search(r',Description="(?:[^"\\]|\\.)*">$', line):
                raise ValueError("unquoted or malformed metadata description")
            kind = line[2:].split("=", 1)[0]
            ident = re.search(r"<ID=([^,>]+)", line)
            if not ident:
                raise ValueError("metadata missing ID")
            if kind != "FILTER" and not re.search(r",Number=(?:[0-9]+|[ARG]),Type=(?:Integer|Float|String|Character|Flag),", line):
                raise ValueError("missing Number/Type")
            declarations[(kind, ident[1])] = line
        elif line.startswith("#CHROM"):
            header = line.split("\t")
            if len(header) != 10 or header[:9] != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]:
                raise ValueError("malformed column header")
        elif line.startswith("#"):
            continue
        else:
            if header is None or ntests is None:
                raise ValueError("records before header or missing test count")
            fields = line.split("\t")
            if len(fields) != 10:
                raise ValueError("record does not have ten columns")
            chrom, pos_text, _id, ref, alt_text, qual, filt, info_text, fmt, sample = fields
            pos = int(pos_text)
            if chrom not in fasta or chrom not in contigs or contigs[chrom] != len(fasta[chrom]):
                raise ValueError("contig missing or wrong length")
            if pos < 1 or fasta[chrom][pos - 1:pos - 1 + len(ref)] != ref:
                raise ValueError("REF does not match FASTA")
            if len(ref) != 1 or ref not in "ACGT" or qual != ".":
                raise ValueError("SNV representation or QUAL invalid")
            alts = alt_text.split(",")
            if not alts or len(alts) != len(set(alts)) or any(len(a) != 1 or a not in "ACGT" or a == ref for a in alts):
                raise ValueError("invalid ALT list")
            if previous and (list(fasta).index(chrom), pos) < previous:
                raise ValueError("records out of order")
            previous = (list(fasta).index(chrom), pos)
            info = parse_info(info_text)
            for key in info:
                if ("INFO", key) not in declarations:
                    raise ValueError(f"undeclared INFO {key}")
            for key in ["AF", "PERR", "PCORR", "PMETHOD", "SBP", "SAF", "SAR", "MBQ", "MMQ", "MAQ", "AS_FILTER"]:
                if len(info[key]) != len(alts):
                    raise ValueError(f"wrong {key} Number=A cardinality")
            if len(info["AD"]) != len(alts) + 1:
                raise ValueError("wrong AD Number=R cardinality")
            depth = int(info["DP"][0])
            ad = list(map(int, info["AD"]))
            other_depth = int(info["OD"][0])
            if sum(ad) + other_depth != depth or depth <= 0 or other_depth < 0:
                raise ValueError("AD and OD do not sum to DP")
            if fmt != "DP:AD:OD:AF" or sample != f"{depth}:{','.join(info['AD'])}:{other_depth}:{','.join(info['AF'])}":
                raise ValueError("sample FORMAT conflicts with INFO")
            union = set()
            for i, a in enumerate(alts):
                af = float(info["AF"][i])
                p = float(info["PERR"][i])
                corrected = float(info["PCORR"][i])
                sbp = float(info["SBP"][i])
                if not math.isclose(af, ad[i + 1] / depth, abs_tol=1e-7):
                    raise ValueError("AF conflicts with AD/DP")
                if not (0 < p <= 1 and 0 <= corrected <= 1 and 0 <= sbp <= 1):
                    raise ValueError("p-value outside probability range")
                if not math.isclose(corrected, min(1.0, p * ntests), rel_tol=2e-6, abs_tol=1e-300):
                    raise ValueError("PCORR conflicts with PERR and test count")
                allele_filters = info["AS_FILTER"][i].split("&")
                if allele_filters != ["PASS"]:
                    union.update(allele_filters)
            site_filters = set() if filt == "PASS" else set(filt.split(";"))
            if filt == "." or site_filters != union:
                raise ValueError("FILTER conflicts with AS_FILTER")
            for key in site_filters:
                if ("FILTER", key) not in declarations:
                    raise ValueError(f"undeclared FILTER {key}")
            if all(key in settings for key in ["minorcall_min_depth", "minorcall_min_alt_count", "minorcall_alpha", "minorcall_strand_alpha"]):
                expected = set()
                if depth < int(settings["minorcall_min_depth"]):
                    expected.add("LOW_DEPTH")
                if ad[1] < int(settings["minorcall_min_alt_count"]):
                    expected.add("LOW_ALT")
                if float(info["PCORR"][0]) > float(settings["minorcall_alpha"]):
                    expected.add("STAT_UNRESOLVED" if info["PMETHOD"][0] == "CHERNOFF_UPPER" else "ERROR_TEST")
                if float(info["SBP"][0]) < float(settings["minorcall_strand_alpha"]):
                    expected.add("STRAND_BIAS")
                if expected != site_filters:
                    raise ValueError("FILTER conflicts with declared thresholds and evidence")
            records += 1
    if header is None or ntests is None:
        raise ValueError("missing header or Bonferroni test count")
    for key in ["minorcall_min_depth", "minorcall_min_alt_count", "minorcall_alpha", "minorcall_strand_alpha"]:
        if key not in settings:
            raise ValueError(f"missing declared filter setting {key}")
    for key in ["AF", "PERR", "PCORR", "PMETHOD", "SBP", "SAF", "SAR", "MBQ", "MMQ", "MAQ", "AS_FILTER"]:
        if not re.search(rf"Number=A,Type=", declarations.get(("INFO", key), "")):
            raise ValueError(f"wrong INFO declaration for {key}")
    if "Number=R,Type=Integer" not in declarations.get(("INFO", "AD"), ""):
        raise ValueError("wrong INFO AD declaration")
    if "Number=1,Type=Integer" not in declarations.get(("INFO", "OD"), ""):
        raise ValueError("wrong INFO OD declaration")
    for key, cardinality in [("DP", "1"), ("AD", "R"), ("OD", "1"), ("AF", "A")]:
        if not re.search(rf"Number={cardinality},Type=", declarations.get(("FORMAT", key), "")):
            raise ValueError(f"wrong FORMAT declaration for {key}")
    return records


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("vcf")
    parser.add_argument("reference")
    args = parser.parse_args()
    try:
        print(f"validated {validate(args.vcf, args.reference)} records")
    except (ValueError, KeyError, IndexError) as exc:
        print(f"invalid minorcall VCF: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
