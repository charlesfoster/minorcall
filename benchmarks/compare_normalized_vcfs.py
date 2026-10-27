"""Summarize allele-level agreement between normalized LoFreq and minorcall VCFs.

Inputs must already be reference-normalized biallelic VCFs. This is agreement,
not accuracy: no truth set is inferred from either caller.
"""

import argparse
import collections
import json
import statistics
from pathlib import Path


def load(path):
    records = {}
    for line in Path(path).open():
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        key = (fields[0], int(fields[1]), fields[3], fields[4])
        if key in records:
            raise ValueError(f"duplicate normalized allele: {key}")
        info = dict(item.split("=", 1) for item in fields[7].split(";") if "=" in item)
        records[key] = {"filter": fields[6], "info": info}
    return records


def kind(key):
    return "SNV" if len(key[2]) == len(key[3]) == 1 else "indel"


def compare(lofreq, minorcall):
    result = {}
    for variant_kind in ("SNV", "indel"):
        l_keys = {key for key in lofreq if kind(key) == variant_kind}
        m_keys = {key for key in minorcall if kind(key) == variant_kind}
        p_keys = {key for key in m_keys if minorcall[key]["filter"] == "PASS"}
        shared = l_keys & m_keys
        af_delta = [
            abs(float(lofreq[key]["info"]["AF"]) - float(minorcall[key]["info"]["AF"]))
            for key in shared
        ]
        result[variant_kind] = {
            "lofreq_raw": len(l_keys),
            "minorcall_candidates": len(m_keys),
            "minorcall_pass": len(p_keys),
            "shared_candidates": len(shared),
            "shared_pass": len(l_keys & p_keys),
            "lofreq_absent_minorcall_candidate": len(l_keys - m_keys),
            "lofreq_filtered_minorcall": len(shared - p_keys),
            "minorcall_pass_absent_lofreq": len(p_keys - l_keys),
            "minorcall_filter_reasons_on_lofreq_alleles": dict(
                collections.Counter(minorcall[key]["filter"] for key in shared - p_keys)
            ),
            "shared_median_absolute_af_difference": statistics.median(af_delta)
            if af_delta
            else None,
        }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("lofreq_vcf")
    parser.add_argument("minorcall_vcf")
    args = parser.parse_args()
    print(json.dumps(compare(load(args.lofreq_vcf), load(args.minorcall_vcf)), indent=2))


if __name__ == "__main__":
    main()
