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
            allele_fields += ["IEQ", "REALN"] if indel_record else ["MBQ", "MAQ"]
            if ("INFO", "LPERR") in declarations:
                allele_fields.append("LPERR")
            for key in allele_fields:
                if len(info[key]) != len(alts):
                    raise ValueError(f"wrong {key} Number=A cardinality")
            for key in ["FRAGP", "ENDP"]:
                if key in info and not 0 < float(info[key][0]) <= 1:
                    raise ValueError(f"{key} outside probability range")
            if float(info["SOR"][0]) < 0:
                raise ValueError("negative SOR")
            if indel_record:
                if len(info.get("UNDECIDED", [])) != 1 or len(info.get("VARIANT_TYPE", [])) != 1:
                    raise ValueError("missing indel provenance")
                if not 0 <= int(info["REALN"][0]) <= int(info["AD"][1]):
                    raise ValueError("more realigned than alternate molecules")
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
            if fmt == "GT:DP:AD:OD:AF":      # --genotype-min-af adds a haploid GT in front
                genotype, sample = sample.split(":", 1)
                fmt = "DP:AD:OD:AF"
                if genotype not in ("0", "1"):
                    raise ValueError("GT must be 0 or 1")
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
            long_reads = (
                settings.get("minorcall_reads") == "long"
                or "Long reads also:" in declarations.get(("FILTER", "STRAND_BIAS"), "")
            )
            expected = set()
            if depth < int(settings["minorcall_min_depth"]):
                expected.add("LOW_DEPTH")
            if ad[1] < int(settings["minorcall_min_alt_count"]):
                expected.add("LOW_ALT")
            if float(info["PCORR"][0]) > float(settings["minorcall_alpha"]):
                expected.add("STAT_UNRESOLVED" if info["PMETHOD"][0] == "CHERNOFF_UPPER" else "ERROR_TEST")
            floor = float(settings.get("minorcall_min_af_indel", settings["minorcall_min_af"])
                          if indel_record else settings["minorcall_min_af"])
            if floor > 0 and ad[1] / depth < floor:
                expected.add("LOW_AF")
            if (indel_record and long_reads and "LOW_AF" in site_filters
                    and abs(len(alts[0]) - len(ref)) <= 2
                    and "minorcall_controls" not in settings):
                expected.add("LOW_AF")
            significant = float(info["SBP"][0]) < float(settings["minorcall_strand_alpha"])
            large = float(info["SOR"][0]) > float(settings.get("minorcall_sor_max", "inf"))
            strand_test = settings.get("minorcall_strand_test", "both")
            one_strand = {"fisher": significant, "sor": large, "both": significant and large}[strand_test]
            # Overlapping mates: most pairs disagreeing marks a one-mate error; agreeing pairs can
            # confirm the allele, which lifts the one-strand test's call (not decidable from INFO).
            mpa, mpd = int(info.get("MPA", ["0"])[0]), int(info.get("MPD", ["0"])[0])
            if mpd >= 3 and mpd > mpa:
                expected.add("STRAND_BIAS")
            elif one_strand:
                expected.add("STRAND_BIAS")
                if mpa >= 3 and mpa > mpd and "STRAND_BIAS" not in site_filters:
                    expected.discard("STRAND_BIAS")
                if ad[1] > depth - ad[1] and "STRAND_BIAS" not in site_filters:
                    expected.discard("STRAND_BIAS")
            # Site-wide strand evidence is only partially recoverable from INFO. For an
            # unstratified indel without overlapping mates, SAF and SAR give every ALT
            # observation. For any expected forward share, site_balance is at least
            # min(SAF, SAR) / (SAF + SAR). Use that bound to reject impossible flags.
            if long_reads and "STRAND_BIAS" in site_filters:
                possible = True
                if indel_record and settings.get("minorcall_primer_strata") == "false" and mpa == mpd == 0:
                    fw, rv = (int(info[k][0]) for k in ("SAF", "SAR"))
                    limits = re.search(r"when SOR exceeds ([0-9.]+) or one strand holds under ([0-9.]+)",
                                       declarations.get(("FILTER", "STRAND_BIAS"), ""))
                    if limits and fw + rv == ad[1] and fw and rv:
                        skew_sor, min_share = map(float, limits.groups())
                        # VCF prints SOR to three decimal places.
                        possible = (float(info["SOR"][0]) + 0.0005 > skew_sor
                                    or min(fw, rv) / (fw + rv) < min_share)
                if possible:
                    expected.add("STRAND_BIAS")
            if (not indel_record and "ENDP" in info and float(info["ENDP"][0]) <= 0.001
                    and float(info["ENDD"][0]) < 0.5 * float(info["ENDB"][0])):
                expected.add("READ_END")
            if "SPANNING_DEL" in site_filters and ("FILTER", "SPANNING_DEL") in declarations:
                expected.add("SPANNING_DEL")
            if (indel_record and long_reads and "MESSY_LOCUS" in site_filters
                    and ("FILTER", "MESSY_LOCUS") in declarations):
                expected.add("MESSY_LOCUS")
            # Linkage rescue (LINK / HLINK / LINKX) clears pre-rescue filters.
            if any(tag in info for tag in ("LINK", "HLINK", "LINKX")):
                for entry in info.get("LINKXF", []):
                    for lifted in entry.split("&"):
                        if lifted and ("FILTER", lifted) not in declarations:
                            raise ValueError(f"undeclared LINKXF filter {lifted}")
                spanning = "SPANNING_DEL" if "SPANNING_DEL" in expected else None
                expected.clear()
                if spanning is not None:
                    expected.add(spanning)
            # Control filtering runs last on otherwise PASSing alleles.
            if info.get("CTRL") == ["present"]:
                expected = {"IN_CONTROL"}
            elif "IN_CONTROL" in site_filters:
                raise ValueError("IN_CONTROL without CTRL=present")
            if expected != site_filters:
                raise ValueError("FILTER conflicts with declared thresholds and evidence")
            records += 1
    if header is None or ntests is None:
        raise ValueError("missing header or Bonferroni test count")
    for key in ["minorcall_min_depth", "minorcall_min_alt_count", "minorcall_alpha",
                "minorcall_strand_alpha", "minorcall_min_af"]:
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
        for key, number, kind in [("IEQ", "A", "Float"), ("REALN", "A", "Integer"),
                                  ("UNDECIDED", "1", "Integer"), ("VARIANT_TYPE", "1", "String")]:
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
