"""Scoring shared by every dataset.

Calls and truth are left-normalised in pure python (same code for both) and compared as exact
(chrom, pos, ref, alt); multi-base substitutions are split into SNVs first. Haplotype-aware
matchers such as RTG vcfeval are deliberately not used: in a mixture several alleles
legitimately share a site and they mis-score it.

The allele-fraction floor is applied to the default calls of every caller identically. A
default call is a true positive if it matches the truth, ignored if it falls in the dataset's
ignore list, and an error otherwise (but calls at or above the dataset's `cap` allele fraction
are never errors: in a pure control they are fixed differences from the assembly).
"""
import csv
import pathlib

FLOORS = [0.0, 0.005, 0.01, 0.02, 0.03, 0.05]


def normalise(pos, ref, alt, seq):
    """Trim shared bases, then left-align indels (VCF convention: anchored on the base before)."""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    if len(ref) != len(alt):
        while ref[-1] == alt[-1] and pos > 1:
            ref, alt, pos = seq[pos - 2] + ref[:-1], seq[pos - 2] + alt[:-1], pos - 1
        while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
            ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def keys(chrom, pos, ref, alt, seqs):
    """Normalised allele keys of one record; an equal-length multi-base change gives one SNV each."""
    if len(ref) == len(alt) > 1:
        return [(chrom, pos + i, a, b) for i, (a, b) in enumerate(zip(ref, alt)) if a != b]
    return [(chrom,) + normalise(pos, ref, alt, seqs[chrom])]


def kind(key):
    return "snv" if len(key[2]) == 1 == len(key[3]) else "indel"


def tsv(path):
    with open(path) as h:
        return list(csv.DictReader(h, delimiter="\t"))


def collapse(rows, seqs):
    """{key: [af, default, score]}: one entry per normalised allele, strongest evidence kept."""
    calls = {}
    for r in rows:
        if r["alt"] in ("", "*") or r["alt"][0] == "<":
            continue
        for k in keys(r["chrom"], int(r["pos"]), r["ref"], r["alt"], seqs):
            af, default, score = float(r["af"]), str(r["default"]) == "True", float(r["score"])
            old = calls.get(k)
            if old is None:
                calls[k] = [af, default, score]
            else:
                old[0] = max(old[0], af)
                old[1] = old[1] or default
                old[2] = max(old[2], score)
    return calls


class Truth:
    """Exact truth alleles, optional truth events, and the alleles/sites/regions to ignore."""

    def __init__(self, seqs, truth_file=None, ignore_file=None, events_file=None, indel_match="exact"):
        self.alleles, self.events = {}, []
        for r in tsv(truth_file) if truth_file else []:
            for k in keys(r["chrom"], int(r["pos"]), r["ref"], r["alt"], seqs):
                self.alleles[k] = r.get("id") or "%s:%d:%s>%s" % k
        # an event is a deletion/insertion of `size` bases anywhere in [start, end]: for truth
        # that is written several ways by different aligners
        # indel_match="exact" scores them by their one listed allele (pos, ref, alt) instead
        for r in tsv(events_file) if events_file else []:
            if indel_match == "event":
                self.events.append((r["id"], r["chrom"], int(r["start"]), int(r["end"]), r["kind"], int(r["size"])))
            else:
                for k in keys(r["chrom"], int(r["pos"]), r["ref"], r["alt"], seqs):
                    self.alleles[k] = r["id"]
        self.ignore_alleles, self.ignore_sites, self.ignore_regions = set(), set(), []
        for r in tsv(ignore_file) if ignore_file else []:
            start, end, wild = int(r["start"]), int(r["end"]), r["ref"] == "*"
            if not wild:
                self.ignore_alleles.update(keys(r["chrom"], start, r["ref"], r["alt"], seqs))
            elif start == end:
                self.ignore_sites.add((r["chrom"], start))
            else:
                self.ignore_regions.append((r["chrom"], start, end))
        self.n = len(self.alleles) + len(self.events)
        self.indel_ids = {t for k, t in self.alleles.items() if kind(k) == "indel"} | {e[0] for e in self.events}

    def match(self, key):
        """Truth id a call matches, or None."""
        if key in self.alleles:
            return self.alleles[key]
        if kind(key) == "indel":
            size = len(key[2]) - len(key[3])
            for tid, chrom, start, end, ekind, esize in self.events:
                if key[0] == chrom and start <= key[1] <= end and size == (esize if ekind == "del" else -esize):
                    return tid
        return None

    def ignored(self, key):
        return (key in self.ignore_alleles or key[:2] in self.ignore_sites
                or any(c == key[0] and a <= key[1] <= b for c, a, b in self.ignore_regions))


def score_sample(calls, truth, cap, floors=FLOORS):
    """One result dict per floor: tp, truth_n, tp_indel, truth_indel, errors_snv, errors_indel;
    tp_any is the truth found among all candidates, whatever the caller thought of them."""
    tp_any = len({truth.match(k) for k in calls} - {None})
    out = []
    for floor in floors:
        found, errors = set(), {"snv": 0, "indel": 0}
        for k, (af, default, _) in calls.items():
            if not default or (af < floor if af == af else floor > 0):   # no allele fraction: floor 0 only
                continue
            tid = truth.match(k)
            if tid:
                found.add(tid)
            elif not truth.ignored(k) and not af >= cap:
                errors[kind(k)] += 1
        out.append(dict(floor=floor, tp=len(found), truth_n=truth.n,
                        tp_indel=len(found & truth.indel_ids), truth_indel=len(truth.indel_ids), errors_snv=errors["snv"],
                        errors_indel=errors["indel"], tp_any=tp_any))
    return out


COLUMNS = ["dataset", "sample", "group", "caller", "indel_match", "floor", "tp", "truth_n", "tp_indel",
           "truth_indel", "errors_snv", "errors_indel", "tp_any"]


def write_tsv(path, results):
    with open(path, "w") as h:
        h.write("\t".join(COLUMNS) + "\n")
        for r in results:
            h.write("\t".join(f"{r[c]:g}" if c == "floor" else str(r[c]) for c in COLUMNS) + "\n")


def _mean(xs):
    return sum(xs) / len(xs) if xs else float("nan")


def write_markdown(path, name, design, results):
    modes = list(dict.fromkeys(r["indel_match"] for r in results))
    parts = [_markdown(name, design, [r for r in results if r["indel_match"] == m],
                       f"indel matching: {m}" if len(modes) > 1 else None) for m in modes]
    pathlib.Path(path).write_text("\n".join(parts))


def _markdown(name, design, results, subtitle):
    """Tables: truth found by group, then truth found and errors per run at each floor."""
    callers = list(dict.fromkeys(r["caller"] for r in results))
    groups = list(dict.fromkeys(r["group"] for r in results))
    samples = {r["sample"] for r in results}
    lines = [f"# {name}" + (f" ({subtitle})" if subtitle else ""), "", design, "", f"{len(samples)} samples. Counts are default calls of each caller "
             "after the allele-fraction floor; errors are default calls that are neither truth nor "
             "ignored. Only compare callers at the same floor.", ""]

    def cell(rows, field):
        return _mean([r[field] for r in rows])

    def pick(**kw):
        return [r for r in results if all(r[k] == v for k, v in kw.items())]

    if any(r["truth_n"] for r in results):
        for title, field in (("Truth variants found, default calls, no floor", "tp"),
                             ("Truth variants found among all candidates (any filter)", "tp_any")):
            lines += [f"## {title} (found/truth size; mean over the group's runs)", "",
                      "| group | " + " | ".join(callers) + " |", "|---|" + "---|" * len(callers)]
            for g in groups:
                rows = [pick(group=g, caller=c, floor=0.0) for c in callers]
                if not any(r and r[0]["truth_n"] for r in rows):
                    continue
                lines.append(f"| {g} | " + " | ".join(
                    f"{cell(r, field):.1f}/{cell(r, 'truth_n'):.0f}" for r in rows) + " |")
            lines.append("")
    lines += ["## Per run at each floor (mean over all runs; truth found over runs with truth)", "",
              "| floor | metric | " + " | ".join(callers) + " |", "|---|---|" + "---|" * len(callers)]
    for floor in sorted({r["floor"] for r in results}):
        label = "none" if floor == 0 else f"{floor:.1%}"
        cols = {c: pick(caller=c, floor=floor) for c in callers}
        lines.append(f"| {label} | errors SNV | " + " | ".join(f"{cell(v, 'errors_snv'):.1f}" for v in cols.values()) + " |")
        lines.append(f"| {label} | errors indel | " + " | ".join(f"{cell(v, 'errors_indel'):.1f}" for v in cols.values()) + " |")
        if any(r["truth_n"] for r in results):
            with_truth = {c: [r for r in v if r["truth_n"]] for c, v in cols.items()}
            lines.append(f"| {label} | truth found | " + " | ".join(
                f"{cell(v, 'tp'):.1f}" for v in with_truth.values()) + " |")
            lines.append(f"| {label} | recall | " + " | ".join(
                f"{_mean([r['tp'] / r['truth_n'] for r in v]):.3f}" for v in with_truth.values()) + " |")
    controls = [s for s in samples if all(r["truth_n"] == 0 for r in results if r["sample"] == s)]
    if controls and any(r["truth_n"] for r in results):
        lines += ["", f"## Variant-free controls ({', '.join(sorted(controls))}): errors per run", "",
                  "| floor | " + " | ".join(callers) + " |", "|---|" + "---|" * len(callers)]
        for floor in sorted({r["floor"] for r in results}):
            label = "none" if floor == 0 else f"{floor:.1%}"
            lines.append(f"| {label} | " + " | ".join(
                "%.0f (%.0f+%.0f)" % (cell(v, "errors_snv") + cell(v, "errors_indel"), cell(v, "errors_snv"),
                                       cell(v, "errors_indel"))
                for v in ([r for r in pick(caller=c, floor=floor) if r["sample"] in controls] for c in callers)) + " |")
    return "\n".join(lines) + "\n"
