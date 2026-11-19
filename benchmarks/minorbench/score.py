"""Scoring shared by every dataset.

Calls and truth are left-normalised in pure python (same code for both) and compared as exact
(chrom, pos, ref, alt); multi-base substitutions are split into SNVs first. Haplotype-aware
matchers such as RTG vcfeval are deliberately not used: in a mixture several alleles
legitimately share a site and they mis-score it.

Indels additionally have a haplotype mode (`indel_match="hap"`): after the exact pass, the truth indels
still unmatched and the default calls still unmatched are compared as local haplotypes. A set of
truth indels (1-4) and a set of called variants (1-3, at least one indel; unmatched SNV calls may join
them) match when applying each set to the reference gives the same sequence over the span of both
sets plus a flank, with the truth SNVs near the window applied on both sides (as in RTG vcfeval's
haplotype comparison, but on one locus at a time and without any other caller's mixture assumptions).
Each call is used once, so one call cannot match two truth events unless together they are one
haplotype change. `exact` keeps the old rule (exact allele only) for comparison.

The allele-fraction floor is applied to the default calls of every caller identically. A
default call is a true positive if it matches the truth, ignored if it falls in the dataset's
ignore list, and an error otherwise (but calls at or above the dataset's `cap` allele fraction
are never errors: in a pure control they are fixed differences from the assembly).
"""
import bisect
import csv
import itertools
import pathlib

from .util import sh

FLOORS = [0.0, 0.005, 0.01, 0.02, 0.03, 0.05]
HAP_PAD = 12        # a call can stand for a truth indel if it lies within this many bases of it
HAP_FLANK = 8       # bases either side of the changed span that must agree as well
HAP_MAX_TRUTH = 4   # most truth indels judged as one haplotype change
HAP_MAX_CALLS = 3   # most calls judged as one haplotype change
HAP_MAX_CAND = 10   # most nearby calls tried per truth indel (nearest first)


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
    """Normalised allele keys of one record; an equal-length multi-base change gives one SNV each.
    Bases are upper-cased: the HCMV truth for Merlin writes the anchor base of its indels in lower case."""
    ref, alt = ref.upper(), alt.upper()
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

    def __init__(self, seqs, truth_file=None, ignore_file=None, events_file=None, indel_match="exact",
                 unsupported_file=None, sample=None):
        self.seqs, self.hap = seqs, indel_match == "hap"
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
        # truth indels no read carries (or that are not minor): sample, chrom, pos, ref, alt, reason;
        # "*" in sample = every sample. They stay in `alleles` (and can be found); scoring reports
        # the denominator with and without them
        self.unsupported = {}
        for r in tsv(unsupported_file) if unsupported_file else []:
            if r["sample"] in ("*", sample):
                for k in keys(r["chrom"], int(r["pos"]), r["ref"], r["alt"], seqs):
                    if k in self.alleles:
                        self.unsupported[self.alleles[k]] = r["reason"]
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

    def resolve(self, calls):
        """({truth id found}, {call key: truth id}) for an iterable of call keys: exact (or event)
        matches first, then, in haplotype mode, haplotype equivalents of the truth still missing."""
        used = {}
        for k in calls:
            tid = self.match(k)
            if tid:
                used[k] = tid
        found = set(used.values())
        if self.hap:
            free = [k for k in calls if k not in used]
            missing = [(k, t) for k, t in self.alleles.items() if kind(k) == "indel" and t not in found]
            if missing and free:
                for cs, tids in _hap_match(self, missing, free):
                    for c in cs:
                        used[c] = tids[0]
                    found.update(tids)
        return found, used

    def ignored(self, key):
        return (key in self.ignore_alleles or key[:2] in self.ignore_sites
                or any(c == key[0] and a <= key[1] <= b for c, a, b in self.ignore_regions))


def _variant(key):
    """(start, end, replacement) of a normalised allele on the 0-based reference; the anchor base of
    an indel is not part of the change."""
    _, pos, ref, alt = key
    s, e = pos - 1, pos - 1 + len(ref)
    if len(ref) != len(alt) and ref[0] == alt[0]:
        return s + 1, e, alt[1:]
    return s, e, alt


def _apply(seq, lo, hi, variants):
    """Reference [lo, hi) with the variants applied; one that overlaps an earlier one is dropped."""
    out, i = [], lo
    for s, e, a in sorted(variants):
        if s < i or e > hi:
            continue
        out.append(seq[i:s])
        out.append(a)
        i = e
    out.append(seq[i:hi])
    return "".join(out)


def _hap_match(truth, missing, free):
    """Haplotype matches between truth indels still missing, [(key, id)], and calls still free, [key]:
    a list of (call keys, truth ids). Smallest sets first (one truth indel against one call, then
    two, ...), so a bigger set is only used when no smaller one explains the truth. A call, and a
    truth indel, is used at most once."""
    calls = {}
    for k in free:
        calls.setdefault(k[0], []).append(k)
    for v in calls.values():
        v.sort(key=lambda k: k[1])
    call_pos = {c: [k[1] for k in v] for c, v in calls.items()}
    snv_alt, snv_pos = {}, {}
    for k in truth.alleles:
        if kind(k) == "snv":
            snv_alt[k[:2]] = k[3]
            snv_pos.setdefault(k[0], []).append(k[1])
    for v in snv_pos.values():
        v.sort()
    todo = sorted(missing)
    done, taken, matches = set(), set(), []

    def nearby_calls(chrom, lo, hi):
        ks, ps = calls.get(chrom, []), call_pos.get(chrom, [])
        out = []
        for i in range(bisect.bisect_left(ps, lo - HAP_PAD - 60), len(ks)):
            if ps[i] > hi + HAP_PAD + 1:
                break
            s, e, _ = _variant(ks[i])
            if ks[i] not in taken and e >= lo - HAP_PAD and s <= hi + HAP_PAD:
                out.append((abs((s + e - lo - hi) / 2), ks[i]))
        return [k for _, k in sorted(out)[:HAP_MAX_CAND]]

    for size in range(1, HAP_MAX_TRUTH + 1):
        tried = set()
        for k0, t0 in todo:
            if t0 in done:
                continue
            s0, e0, _ = _variant(k0)
            pool = [(k, t) for k, t in todo if k != k0 and k[0] == k0[0] and t not in done
                    and _variant(k)[1] >= s0 - HAP_PAD and _variant(k)[0] <= e0 + HAP_PAD]
            pool = sorted(pool, key=lambda kt: abs(kt[0][1] - k0[1]))[:HAP_MAX_TRUTH - 1]
            for extra in itertools.combinations(pool, size - 1):
                ts = [(k0, t0)] + list(extra)
                ids = tuple(sorted(t for _, t in ts))
                if ids in tried or any(t in done for t in ids):
                    continue
                tried.add(ids)
                tv = [_variant(k) for k, _ in ts]
                lo, hi = min(v[0] for v in tv), max(v[1] for v in tv)
                cands = nearby_calls(k0[0], lo, hi)
                match = None
                for n in range(1, min(HAP_MAX_CALLS, len(cands)) + 1):
                    for cs in itertools.combinations(cands, n):
                        if all(kind(c) == "snv" for c in cs):
                            continue
                        cv = [_variant(c) for c in cs]
                        wlo = max(0, min([lo] + [v[0] for v in cv]) - HAP_FLANK)
                        seq = truth.seqs[k0[0]]
                        whi = min(len(seq), max([hi] + [v[1] for v in cv]) + HAP_FLANK)
                        ps = snv_pos.get(k0[0], [])
                        sv = [(p - 1, p, snv_alt[(k0[0], p)])
                              for p in ps[bisect.bisect_left(ps, wlo + 1):bisect.bisect_right(ps, whi)]]
                        if _apply(seq, wlo, whi, tv + sv) == _apply(seq, wlo, whi, cv + sv):
                            match = cs
                            break
                    if match:
                        break
                if match:
                    taken.update(match)
                    done.update(ids)
                    matches.append((list(match), [t for _, t in ts]))
    return matches


class LowMapq:
    """Positions where fewer than half of the covering reads have MAPQ >= 20 (repeats the aligner could not
    place), from `samtools depth -a` against `samtools depth -a -Q 20` on the sample BAM. The intervals are
    cached in `cache` (TSV: chrom, start, end; 1-based inclusive) so a BAM is read once."""
    MAPQ = 20

    def __init__(self, bam, cache):
        cache = pathlib.Path(cache)
        if not cache.exists():
            cache.parent.mkdir(parents=True, exist_ok=True)
            tmp = cache.with_suffix(".tmp")
            sh(f"paste <(samtools depth -a {bam}) <(samtools depth -a -Q {self.MAPQ} {bam}) | "
               "awk -v OFS='\\t' '$3 > 0 && 2 * $6 < $3 {if ($1 == c && $2 == e + 1) e = $2; else "
               "{if (c != \"\") print c, b, e; c = $1; b = $2; e = $2}} END {if (c != \"\") print c, b, e}' "
               f"> {tmp}")
            tmp.rename(cache)
        self.iv = {}
        for line in cache.read_text().splitlines():
            c, b, e = line.split("\t")
            self.iv.setdefault(c, []).append((int(b), int(e)))
        self.starts = {c: [b for b, _ in v] for c, v in self.iv.items()}

    def __call__(self, chrom, pos):
        v = self.iv.get(chrom)
        if v:
            i = bisect.bisect_right(self.starts[chrom], pos) - 1
            if i >= 0 and v[i][1] >= pos:
                return "repeat"
        return "unique"

    def bases(self):
        return sum(e - b + 1 for v in self.iv.values() for b, e in v)


def score_sample(calls, truth, cap, floors=FLOORS, region=None):
    """One result dict per floor: tp, truth_n, tp_indel, truth_indel, errors_snv, errors_indel;
    tp_any is the truth found among all candidates, whatever the caller thought of them.
    truth_unsup counts truth indels the reads do not support (see `Truth.unsupported`); tp_indel_sup
    is the indel truth found among the others, so tp_indel / truth_indel and
    tp_indel_sup / (truth_indel - truth_unsup) are both available.
    With `region` (a function (chrom, pos) -> class name, e.g. `LowMapq`) every floor gives one row per
    class as well, with `region` set to the class ("all" is the whole genome). Matching is done once on
    the whole sample; a truth allele belongs to the class of its position, an error to that of the call."""
    classes = ["all"] + (["unique", "repeat"] if region else [])
    where = {}      # truth id -> class
    for k, t in truth.alleles.items():
        where[t] = region(k[0], k[1]) if region else "all"
    for t, chrom, start, *_ in truth.events:
        where[t] = region(chrom, start) if region else "all"
    n_class = {c: 0 for c in classes}
    for k, t in truth.alleles.items():
        n_class["all"] += 1
        if region:
            n_class[where[t]] += 1
    for t, *_ in truth.events:
        n_class["all"] += 1
        if region:
            n_class[where[t]] += 1
    unsup = set(truth.unsupported) & truth.indel_ids
    in_class = lambda ids, c: {t for t in ids if c == "all" or where.get(t) == c}
    all_found = truth.resolve(list(calls))[0]
    out = []
    for floor in floors:
        errors = {c: {"snv": 0, "indel": 0} for c in classes}
        chosen = [k for k, (af, default, _) in calls.items()
                  if default and not (af < floor if af == af else floor > 0)]   # no allele fraction: floor 0 only
        found, used = truth.resolve(chosen)
        for k in chosen:
            if k not in used and not truth.ignored(k) and not calls[k][0] >= cap:
                errors["all"][kind(k)] += 1
                if region:
                    errors[region(k[0], k[1])][kind(k)] += 1
        for c in classes:
            f = in_class(found, c)
            indel_found = f & truth.indel_ids
            out.append(dict(floor=floor, region=c, tp=len(f), truth_n=n_class[c],
                            tp_indel=len(indel_found), truth_indel=len(in_class(truth.indel_ids, c)),
                            errors_snv=errors[c]["snv"], errors_indel=errors[c]["indel"],
                            tp_any=len(in_class(all_found, c)), truth_unsup=len(in_class(unsup, c)),
                            tp_indel_sup=len(indel_found - unsup)))
    return out


COLUMNS = ["dataset", "sample", "group", "caller", "indel_match", "floor", "region", "tp", "truth_n", "tp_indel",
           "truth_indel", "errors_snv", "errors_indel", "tp_any", "truth_unsup", "tp_indel_sup"]


def write_tsv(path, results):
    with open(path, "w") as h:
        h.write("\t".join(COLUMNS) + "\n")
        for r in results:
            h.write("\t".join(f"{r[c]:g}" if c == "floor" else str(r[c]) for c in COLUMNS) + "\n")


def _mean(xs):
    return sum(xs) / len(xs) if xs else float("nan")


def write_markdown(path, name, design, results):
    modes = list(dict.fromkeys(r["indel_match"] for r in results))
    whole = [r for r in results if r["region"] == "all"]
    parts = [_markdown(name, design, [r for r in whole if r["indel_match"] == m],
                       f"indel matching: {m}" if len(modes) > 1 else None)
             + _regions([r for r in results if r["indel_match"] == m]) for m in modes]
    pathlib.Path(path).write_text("\n".join(parts))


def _regions(results):
    """Recall and errors in unique and low-MAPQ (repeat) regions: pooled over runs with truth (recall) and mean over
    all runs (errors, SNV+indel), at two floors; empty when the scoring had no region split."""
    if not any(r["region"] == "repeat" for r in results):
        return ""
    callers = list(dict.fromkeys(r["caller"] for r in results))
    lines = ["", "## Unique and low-MAPQ (repeat) regions", "",
             "A position is repeat when fewer than half of the reads covering it have MAPQ >= 20. Recall over runs with "
             "truth, pooled (truth found in the class / truth in the class); errors per run (SNV+indel), mean over all runs.", ""]
    for floor in (0.0, 0.01):
        lines += [f"floor {'none' if floor == 0 else f'{floor:.0%}'}", "",
                  "| caller | unique recall | unique errors | repeat recall | repeat errors |", "|---|---|---|---|---|"]
        for c in callers:
            cells = []
            for reg in ("unique", "repeat"):
                rows = [r for r in results if r["caller"] == c and r["floor"] == floor and r["region"] == reg]
                t = [r for r in rows if r["truth_n"]]
                cells.append(f"{sum(r['tp'] for r in t) / sum(r['truth_n'] for r in t):.3f}" if t else "-")
                cells.append(f"{_mean([r['errors_snv'] + r['errors_indel'] for r in rows]):.1f}")
            lines.append(f"| {c} | {cells[0]} | {cells[1]} | {cells[2]} | {cells[3]} |")
        lines.append("")
    return "\n".join(lines) + "\n"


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
