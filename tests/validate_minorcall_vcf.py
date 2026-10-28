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
    indel_tests = None
    settings = {}
    contigs = {}
    declarations = {}
    header = None
    records = 0
    seen_indel = False
    previous = None
    for line in lines[1:]:
        if line.startswith("##minorcall_bonferroni_tests="):
            ntests = int(line.split("=", 1)[1])
        elif line.startswith("##minorcall_indel_bonferroni_tests="):
            indel_tests = int(line.split("=", 1)[1])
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
            if not ref or any(b not in "ACGT" for b in ref) or qual != ".":
                raise ValueError("REF representation or QUAL invalid")
            alts = alt_text.split(",")
            if not alts or len(alts) != len(set(alts)) or any(not a or any(b not in "ACGT" for b in a) or a == ref for a in alts):
                raise ValueError("invalid ALT list")
            indel_record = any(len(a) != len(ref) for a in alts)
            if indel_record:
                seen_indel = True
                if indel_tests is None or len(alts) != 1 or not (ref[0] == alts[0][0] or (pos == 1 and ref[-1] == alts[0][-1])):
                    raise ValueError("indel lacks valid padding or test count")
            elif len(ref) != 1 or any(len(a) != 1 for a in alts):
                raise ValueError("non-SNV substitution is unsupported")
            if previous and (list(fasta).index(chrom), pos) < previous:
                raise ValueError("records out of order")
            previous = (list(fasta).index(chrom), pos)
            info = parse_info(info_text)
            for key in info:
                if ("INFO", key) not in declarations:
                    raise ValueError(f"undeclared INFO {key}")
            allele_fields = ["AF", "PERR", "PCORR", "PMETHOD", "SBP", "SAF", "SAR", "MMQ", "AS_FILTER", "SOR"]
            allele_fields += ["MIQ", "MIAQ", "UNSCORED"] if indel_record else ["MBQ", "MAQ"]
            if ("INFO", "LPERR") in declarations:
                allele_fields.append("LPERR")
            for key in allele_fields:
                if len(info[key]) != len(alts):
                    raise ValueError(f"wrong {key} Number=A cardinality")
            assessed = "FRAGP" in info
            if assessed:
                for key in ["NFRAG", "FRAGP", "ENDD", "ENDB", "ENDP"]:
                    if len(info.get(key, [])) != len(alts):
                        raise ValueError(f"wrong {key} Number=A cardinality")
                if not (0 < float(info["FRAGP"][0]) <= 1 and 0 < float(info["ENDP"][0]) <= 1):
                    raise ValueError("artefact p-value outside probability range")
                if not 1 <= int(info["NFRAG"][0]) <= int(info["AD"][1]):
                    raise ValueError("NFRAG outside 1..alternate count")
            elif any(key in info for key in ["NFRAG", "ENDP", "AMPP", "AMPCOUNT"]):
                raise ValueError("artefact evidence on an allele that failed the error test")
            if float(info["SOR"][0]) < 0:
                raise ValueError("negative SOR")
            if indel_record:
                if len(info.get("RAWPOS", [])) != 1 or len(info.get("VARIANT_TYPE", [])) != 1:
                    raise ValueError("missing indel provenance")
                raw_pos = int(info["RAWPOS"][0])
                if raw_pos < pos or raw_pos > len(fasta[chrom]):
                    raise ValueError("invalid raw indel anchor")
                expected_type = "INS" if len(alts[0]) > len(ref) else "DEL"
                if info["VARIANT_TYPE"] != [expected_type]:
                    raise ValueError("indel type conflicts with alleles")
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
                if "LPERR" in info:
                    lperr = float(info["LPERR"][i])
                    # Unfloored, so at least as significant as the floored PERR.
                    if not math.isfinite(lperr) or lperr < 0 or lperr < -math.log10(p) - 1e-3:
                        raise ValueError("LPERR conflicts with PERR")
                family_tests = indel_tests if indel_record else ntests
                if not math.isclose(corrected, min(1.0, p * family_tests), rel_tol=2e-6, abs_tol=1e-300):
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
                floor = float(settings.get("minorcall_min_af_indel" if indel_record else "minorcall_min_af", 0))
                if floor > 0 and ad[1] / depth < floor:
                    expected.add("LOW_AF")
                significant = float(info["SBP"][0]) < float(settings["minorcall_strand_alpha"])
                large = float(info["SOR"][0]) > float(settings.get("minorcall_sor_max", "inf"))
                strand_test = settings.get("minorcall_strand_test", "fisher")
                if {"fisher": significant, "sor": large, "both": significant and large}[strand_test]:
                    expected.add("STRAND_BIAS")
                allowed_extra = (
                    {"INDEL_QUALITY_INCOMPLETE", "ALIGNMENT_AMBIGUITY", "NO_ALIGNMENT_QUALITY"}
                    if indel_record else set()
                )
                artefact = {"LOW_INDEPENDENT_SUPPORT", "READ_POSITION_BIAS", "AMPLICON_BIAS"}
                if assessed:
                    if "minorcall_independence_alpha" in settings and \
                            float(info["FRAGP"][0]) < float(settings["minorcall_independence_alpha"]):
                        expected.add("LOW_INDEPENDENT_SUPPORT")
                    if "minorcall_position_alpha" in settings and \
                            float(info["ENDP"][0]) < float(settings["minorcall_position_alpha"]) and \
                            float(info["ENDD"][0]) <= float(settings["minorcall_position_ratio"]) * float(info["ENDB"][0]):
                        expected.add("READ_POSITION_BIAS")
                    if "AMPLICON_BIAS" in site_filters:
                        # Needs the amplicon table; check what the record itself shows.
                        if "minorcall_amplicon_alpha" not in settings or \
                                float(info.get("AMPP", ["1"])[0]) >= float(settings["minorcall_amplicon_alpha"]):
                            raise ValueError("AMPLICON_BIAS without a significant AMPP")
                        expected.add("AMPLICON_BIAS")
                if expected != site_filters - allowed_extra:
                    raise ValueError("FILTER conflicts with declared thresholds and evidence")
                if not (site_filters & artefact) <= (expected & artefact):
                    raise ValueError("artefact filter without its evidence")
            records += 1
    if header is None or ntests is None:
        raise ValueError("missing header or Bonferroni test count")
    for key in ["minorcall_min_depth", "minorcall_min_alt_count", "minorcall_alpha", "minorcall_strand_alpha"]:
        if key not in settings:
            raise ValueError(f"missing declared filter setting {key}")
    for key in ["AF", "PERR", "PCORR", "PMETHOD", "SBP", "SAF", "SAR", "MBQ", "MMQ", "MAQ", "AS_FILTER"] + (["LPERR"] if ("INFO", "LPERR") in declarations else []):
        if not re.search(rf"Number=A,Type=", declarations.get(("INFO", key), "")):
            raise ValueError(f"wrong INFO declaration for {key}")
    if "Number=R,Type=Integer" not in declarations.get(("INFO", "AD"), ""):
        raise ValueError("wrong INFO AD declaration")
    if "Number=1,Type=Integer" not in declarations.get(("INFO", "OD"), ""):
        raise ValueError("wrong INFO OD declaration")
    for key, cardinality in [("DP", "1"), ("AD", "R"), ("OD", "1"), ("AF", "A")]:
        if not re.search(rf"Number={cardinality},Type=", declarations.get(("FORMAT", key), "")):
            raise ValueError(f"wrong FORMAT declaration for {key}")
    if seen_indel:
        for key in ["MIQ", "MIAQ"]:
            if "Number=A,Type=Float" not in declarations.get(("INFO", key), ""):
                raise ValueError(f"wrong INFO declaration for {key}")
        if "Number=A,Type=Integer" not in declarations.get(("INFO", "UNSCORED"), ""):
            raise ValueError("wrong INFO declaration for UNSCORED")
        for key, number, kind in [("RAWPOS", "1", "Integer"), ("VARIANT_TYPE", "1", "String")]:
            if f"Number={number},Type={kind}" not in declarations.get(("INFO", key), ""):
                raise ValueError(f"wrong INFO declaration for {key}")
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
