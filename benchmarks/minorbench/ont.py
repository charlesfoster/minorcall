"""Frozen Oxford Nanopore benchmark target: manifest, calling, stratified scoring, acceptance comparison.

All runs are TUNING data: every one was used while the long-read settings were developed. Two sets
(`twist_ba2`, `artic`) have truth derived from minorcall's own calls on pure runs, so they cannot be held-out
measures of minorcall. Reads and BAMs stay outside the repository under the data root
(`$MINORCALL_BENCH_DATA`); the manifest (`datasets/ont/manifest.tsv`) names every BAM, reference, control,
chemistry, basecaller, library, primer treatment and depth, and `datasets/ont/truth.tsv` holds the truth.

Scoring reuses the suite's matcher (`score.Truth`, haplotype mode for indels) and adds, per truth allele:
event type (SNV, isolated indel, clustered indel = another truth indel within 12 bp, homopolymer indel = run
of 3 or more, primer-edge = within 30 bp of a primer), allele-fraction band, strand balance of the best
candidate, and the allele-fraction error of the call. Pure and clonal runs count every PASS call below 50%
allele fraction as false (50% and above are fixed differences from the reference).
"""
import collections
import csv
import json
import os
import pathlib
import re
import shutil
import statistics
import subprocess
import tempfile
import time

from . import callers as callers_mod
from . import score as S
from .util import log, read_fasta, sh

BENCH = pathlib.Path(__file__).resolve().parent.parent
ONT = BENCH / "datasets" / "ont"
BANDS = [(0.005, 0.01, "0.5-1%"), (0.01, 0.02, "1-2%"), (0.02, 0.05, "2-5%"), (0.05, 0.10, "5-10%"),
         (0.10, 0.50, "10-50%"), (0.50, 9.0, ">=50%")]
BAND_NAMES = [b[2] for b in BANDS]
CLUSTER_BP, PRIMER_BP, HRUN_MIN, MINOR_STRAND = 12, 30, 3, 0.25
FALSE_CAP = 0.5
CALLERS = ["minorcall", "minorcall_control", "clair3_default", "clair3_low"]
CLAIR_TOOL = {"clair3_default": "c3def", "clair3_low": "c3low"}


def data_root():
    return pathlib.Path(os.environ.get("MINORCALL_BENCH_DATA", BENCH / "work")).resolve()


def tsv(path):
    with open(path) as h:
        return list(csv.DictReader(h, delimiter="\t"))


def manifest():
    return {r["run"]: r for r in tsv(ONT / "manifest.tsv")}


def select(subset, runs=None, sets=None):
    """Run ids of the quick subset or the full set, optionally restricted to given runs or sets. A control
    that a selected run needs is added."""
    man = manifest()
    ids = [i for i, r in man.items() if (subset == "full" or r["quick"] == "1")]
    if runs:
        ids = [i for i in man if i in runs]
    if sets:
        ids = [i for i in ids if man[i]["set"] in sets]
    for i in list(ids):
        c = man[i]["control"]
        if c != "-" and c not in ids:
            ids.append(c)
    return [i for i in man if i in ids]


def chem_class(r):
    c = r["chemistry"]
    return "R10.4.1" if "R10" in c else "R9.4.1" if "R9" in c else "unknown"


# ---------------------------------------------------------------- prepare (downsamples, missing alignments)
def prepare(man, ids):
    root = data_root()
    for i in ids:
        r = man[i]
        bam = root / r["bam"]
        if bam.exists() and pathlib.Path(f"{bam}.bai").exists():
            continue
        bam.parent.mkdir(parents=True, exist_ok=True)
        if r["downsample_of"] != "-":
            src = man[r["downsample_of"]]
            frac = float(r["target_depth"]) / float(src["depth_x"])
            if frac >= 1:
                raise SystemExit(f"{i}: parent depth {src['depth_x']} is below the target {r['target_depth']}")
            log(f"downsampling {src['run']} to {r['target_depth']}x (fraction {frac:.4f})")
            sh(f"samtools view -b -s {42 + frac:.6f} {root / src['bam']} -o {bam} && samtools index {bam}")
        elif r["fastq"] != "-":
            mm = shutil.which("minimap2") or os.environ.get("MINIMAP2")
            if not mm:
                raise SystemExit("minimap2 not on PATH (or set MINIMAP2) to align " + i)
            log(f"aligning {i}")
            sh(f"{mm} -ax map-ont -t 4 {root / r['ref']} {root / r['fastq']} 2>/dev/null | samtools sort -@2 -o {bam} - "
               f"&& samtools index {bam}")
        else:
            raise SystemExit(f"{i}: {bam} is missing and the manifest gives no way to make it")


# ---------------------------------------------------------------- calling
def vcf_rows(path):
    """{normalised-later rows}: one dict per alt allele with af, FILTER and strand counts."""
    rows = []
    for chrom, pos, ref, alts, flt, info, _ in callers_mod.vcf_records(path):
        ls = lambda k: info.get(k, "").split(",") if info.get(k) else []
        for n, alt in enumerate(alts):
            def num(k, cast=float, dflt=float("nan")):
                v = ls(k)
                try:
                    return cast(v[n] if len(v) > n else v[0])
                except (ValueError, IndexError):
                    return dflt
            af = num("AF")
            rows.append(dict(chrom=chrom, pos=pos, ref=ref, alt=alt, af=af, filter=flt, default=flt == "PASS", saf=num("SAF", int, -1), sar=num("SAR", int, -1), dp=int(info.get("DP", 0) or 0)))
    return rows


def platform(chemistry):
    """--platform for a run, from the manifest's chemistry (runs whose chemistry was not checked are Nanopore of
    unknown chemistry)."""
    c = chemistry.lower()
    return "ont-r10" if c.startswith("r10") else "ont-r9" if c.startswith("r9") else "ont"


def call_one(man, i, caller, binary, label, out, threads):
    r = man[i]
    root = data_root()
    folder = out / "calls" / i / f"{caller}-{label}"
    vcf = folder / "minorcall.vcf"
    if (folder / "done.json").exists():
        return
    folder.mkdir(parents=True, exist_ok=True)
    cmd = [str(binary), "call", "-r", str(root / r["ref"]), "-b", str(root / r["bam"]), "-o", str(vcf), "-t", str(threads),
           "--platform", platform(r["chemistry"]), "--keep-filtered", "--no-color", "-q"]
    if r["primer_use"] == "mask":
        cmd += ["--primers", str(ONT / r["primers_bed"])]
    if caller == "minorcall_control":
        cmd += ["--control", str(root / man[r["control"]]["bam"])]
    log(f"{i}: {caller}-{label}")
    t = time.perf_counter()
    p = subprocess.run(cmd, capture_output=True, text=True)
    wall = time.perf_counter() - t
    (folder / "stderr.txt").write_text(p.stderr)
    if p.returncode:
        raise RuntimeError(f"{i} {caller} failed: {p.stderr[-500:]}")
    (folder / "done.json").write_text(json.dumps(dict(run=i, caller=caller, wall_s=round(wall, 1), command=" ".join(cmd),
                                                      threads=threads)))


def clair_vcf(man, i, caller):
    """A stored Clair3 VCF from the development comparison (converted to carry AF and DP), or None."""
    r = man[i]
    sub = {"r10_plasmid": "r10", "twist_amp": "twist", "twist_ba2": "probe", "hadv": "hadv", "edited": "edited"}.get(r["set"])
    name = i.replace("_1000x", "_1k") if r["set"] == "r10_plasmid" else i
    if not sub or i.endswith("5000x") or (r["set"] == "twist_amp" and "_mix2_1000x" in i) or i in ("wtA", "ba2_pure_x"):
        return None
    p = data_root() / "clair_cmp" / "vcf" / sub / CLAIR_TOOL[caller] / f"{name}.vcf"
    return p if p.exists() else None


# ---------------------------------------------------------------- scoring
def strand_class(saf, sar):
    if saf < 0 or sar < 0 or saf + sar == 0:
        return "n/a"
    return "balanced" if min(saf, sar) / (saf + sar) >= MINOR_STRAND else "skewed"


def hrun_len(seq, pos, ref, alt):
    """Length of the reference homopolymer run an indel of one repeated base touches, else 0."""
    ins = alt[1:] if len(alt) > len(ref) else ref[1:]
    if not ins or len(set(ins)) != 1:
        return 0
    b, i = ins[0], pos - 1     # i = 0-based index of the anchor
    left = 0
    while i - left >= 0 and seq[i - left] == b:
        left += 1
    right = 0
    while i + 1 + right < len(seq) and seq[i + 1 + right] == b:
        right += 1
    return left + right


def band_of(x):
    return next((n for lo, hi, n in BANDS if lo <= x < hi), None)


def primer_intervals(r):
    if r["primers_bed"] == "-":
        return None
    out = []
    for line in open(ONT / r["primers_bed"]):
        f = line.split("\t")
        if len(f) >= 3 and not line.startswith(("#", "track")):
            out.append((f[0], int(f[1]), int(f[2])))
    return out


def score_run(man, i, vcf, caller, indel_match="hap"):
    """({run-level row}, [per-truth rows]) for one run and caller VCF."""
    r = man[i]
    root = data_root()
    seqs = read_fasta(root / r["ref"])
    truth_rows = [t for t in TRUTH if t["run"] == r["truth_run"]] if r["truth_run"] != "-" else []
    ign = [g for g in IGNORE if g["set"] == r["set"]]
    with tempfile.TemporaryDirectory() as d:
        tf = pathlib.Path(d) / "truth.tsv"
        with open(tf, "w") as h:
            h.write("chrom\tpos\tref\talt\tid\n")
            for t in truth_rows:
                h.write(f"{t['chrom']}\t{t['pos']}\t{t['ref']}\t{t['alt']}\t{t['id']}\n")
        igf = pathlib.Path(d) / "ignore.tsv"
        with open(igf, "w") as h:
            h.write("chrom\tstart\tend\tref\talt\n")
            for g in ign:
                h.write(f"{g['chrom']}\t{g['pos']}\t{g['pos']}\t{g['ref']}\t{g['alt']}\n")
        truth = S.Truth(seqs, tf if truth_rows else None, igf if ign else None, indel_match=indel_match)
    # calls: one record per normalised allele, strongest AF kept
    calls = {}
    for row in vcf_rows(vcf):
        if row["alt"] in ("", "*") or row["alt"][0] == "<":
            continue
        for k in S.keys(row["chrom"], int(row["pos"]), row["ref"], row["alt"], seqs):
            old = calls.get(k)
            if old is None or (row["af"] == row["af"] and (old["af"] != old["af"] or row["af"] > old["af"])):
                calls[k] = dict(row, default=row["default"] or (old or {}).get("default", False))
            elif old is not None:
                old["default"] = old["default"] or row["default"]
    pass_keys = [k for k, v in calls.items() if v["default"]]
    found, used = truth.resolve(pass_keys)
    _, used_any = truth.resolve(list(calls))
    prim = primer_intervals(r)
    inv = {t: k for k, t in truth.alleles.items()}
    indel_keys = [(inv[t["id"]], t) for t in truth_rows if t["id"] in inv and S.kind(inv[t["id"]]) == "indel"]
    detail = []
    for t in truth_rows:
        k = inv.get(t["id"])
        if k is None:
            continue
        kind = S.kind(k)
        pos = k[1]
        tags = ["snv" if kind == "snv" else "indel"]
        if kind == "indel":
            clustered = any(o is not t and o["chrom"] == t["chrom"] and abs(inv[o["id"]][1] - pos) <= CLUSTER_BP for _, o in indel_keys)
            hp = hrun_len(seqs[k[0]], pos, k[2], k[3]) >= HRUN_MIN
            tags += ["clustered" if clustered else "isolated"] + (["homopolymer"] if hp else [])
        edge = None if prim is None else any(c == k[0] and s - PRIMER_BP <= pos - 1 < e + PRIMER_BP for c, s, e in prim)
        if edge:
            tags.append("primer_edge")
        cand = [c for c, tid in used_any.items() if tid == t["id"]]
        best = max(cand, key=lambda c: (calls[c]["af"] == calls[c]["af"], calls[c]["af"]), default=None)
        hit = [c for c, tid in used.items() if tid == t["id"]]
        af = max((calls[c]["af"] for c in hit), default=float("nan"))
        exp = float(t["exp_af"])
        detail.append(dict(run=i, caller=caller, id=t["id"], chrom=t["chrom"], pos=t["pos"], ref=t["ref"], alt=t["alt"], kind=kind,
                           tags=",".join(tags), primer_edge_known=int(prim is not None), exp_af=exp, scored=int(t["scored"]),
                           band=band_of(exp) or "", found=int(t["id"] in found), call_af=af,
                           af_ratio=(af / exp if hit and exp > 0 else float("nan")),
                           candidate=int(best is not None), best_filter=calls[best]["filter"] if best else "none",
                           strand=strand_class(calls[best]["saf"], calls[best]["sar"]) if best else "n/a"))
    fp = collections.Counter()
    fixed = 0
    false_rows = []
    for k in pass_keys:
        if k in used:
            continue
        v = calls[k]
        if truth.ignored(k):
            continue
        if v["af"] >= FALSE_CAP:
            fixed += 1
            continue
        kind = S.kind(k)
        cls = "<1%" if v["af"] < 0.01 else "1-5%" if v["af"] < 0.05 else ">=5%"
        fp[(kind, cls)] += 1
        false_rows.append(dict(run=i, caller=caller, chrom=k[0], pos=k[1], ref=k[2], alt=k[3], kind=kind, af=v["af"], dp=v["dp"],
                               strand=strand_class(v["saf"], v["sar"])))
    scored = [d for d in detail if d["scored"]]
    run_row = dict(run=i, set=r["set"], chemistry=chem_class(r), kind=r["kind"], caller=caller, depth_x=r["depth_x"],
                   truth_n=len(detail), scored_n=len(scored), found_n=sum(d["found"] for d in scored),
                   pass_total=len(pass_keys), fixed_pass=fixed, false_snv=sum(v for (k, _), v in fp.items() if k == "snv"),
                   false_indel=sum(v for (k, _), v in fp.items() if k == "indel"))
    for kind in ("snv", "indel"):
        for cls in ("<1%", "1-5%", ">=5%"):
            run_row[f"false_{kind}_{cls}"] = fp[(kind, cls)]
    return run_row, detail, false_rows


TRUTH, IGNORE = [], []


def load_truth():
    TRUTH[:] = tsv(ONT / "truth.tsv")
    IGNORE[:] = tsv(ONT / "ignore.tsv")


def score_all(man, ids, out, callers, label, indel_match="hap"):
    load_truth()
    runs, details, falses = [], [], []
    for i in ids:
        for caller in callers:
            if caller in CLAIR_TOOL:
                vcf = clair_vcf(man, i, caller)
                name = caller
            else:
                vcf = out / "calls" / i / f"{caller}-{label}" / "minorcall.vcf"
                name = caller
                if not (vcf.parent / "done.json").exists():
                    continue
            if vcf is None or not vcf.exists():
                continue
            if man[i]["kind"] == "control":
                continue
            run_row, d, f = score_run(man, i, vcf, name, indel_match)
            done = vcf.parent / "done.json"
            run_row["wall_s"] = json.loads(done.read_text())["wall_s"] if done.exists() else ""
            runs.append(run_row)
            details += d
            falses += f
    res = out / "results"
    res.mkdir(parents=True, exist_ok=True)
    for name, rows in (("runs.tsv", runs), ("truth_detail.tsv", details), ("false_pass.tsv", falses)):
        if rows:
            with open(res / name, "w") as h:
                cols = list(rows[0])
                h.write("\t".join(cols) + "\n")
                for r in rows:
                    h.write("\t".join(f"{r[c]:.5g}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
    return runs, details, falses


# ---------------------------------------------------------------- summary
def load_results(out):
    res = pathlib.Path(out) / "results"
    conv = lambda rows: [{k: (float(v) if re.fullmatch(r"-?\d+(\.\d+)?(e-?\d+)?|nan", v or "x") else v) for k, v in r.items()} for r in rows]
    return conv(tsv(res / "runs.tsv")), conv(tsv(res / "truth_detail.tsv")), conv(tsv(res / "false_pass.tsv")) \
        if (res / "false_pass.tsv").exists() else []


def _frac(rows):
    return f"{int(sum(r['found'] for r in rows))}/{len(rows)}" if rows else "-"


STRATA = [("SNV", lambda d: "snv" in d["tags"].split(",")), ("isolated indel", lambda d: "isolated" in d["tags"].split(",")),
          ("clustered indel", lambda d: "clustered" in d["tags"].split(",")),
          ("homopolymer indel", lambda d: "homopolymer" in d["tags"].split(",")),
          ("primer-edge", lambda d: "primer_edge" in d["tags"].split(","))]


def summary_md(out, man, title):
    runs, details, falses = load_results(out)
    lines = [f"# {title}", "",
             "All runs are tuning data. `twist_ba2` and `artic` truth is derived from minorcall's own calls on pure runs: "
             "it cannot be a held-out measure. Truth below 0.5% expected (or flagged unreliable) is not scored. "
             "Counts are found/scored truth alleles; PASS calls only; indels matched by haplotype.", ""]
    callers = list(dict.fromkeys(r["caller"] for r in runs))
    groups = list(dict.fromkeys((r["set"], r["chemistry"]) for r in runs))
    for caller in callers:
        lines += [f"## {caller}", "", "### Recall by allele-fraction band (scored truth found / scored), SNV and indel, per set and chemistry", "",
                  "| set | chemistry | type | " + " | ".join(BAND_NAMES) + " | all |", "|---|---|---|" + "---|" * (len(BAND_NAMES) + 1)]
        for st, ch in groups:
            ds = [d for d in details if d["caller"] == caller and man[d["run"]]["set"] == st and chem_class(man[d["run"]]) == ch and d["scored"]]
            for typ in ("snv", "indel"):
                rows = [d for d in ds if d["kind"] == typ]
                if rows:
                    lines.append(f"| {st} | {ch} | {typ} | " + " | ".join(_frac([d for d in rows if d["band"] == b]) for b in BAND_NAMES) +
                                 f" | {_frac(rows)} |")
        lines += ["", "### Recall by event type (scored truth with expected AF >= 2%)", "",
                  "| set | chemistry | " + " | ".join(s for s, _ in STRATA) + " | found when the best candidate is strand-skewed (minor strand < 25%) |", "|---|---|" + "---|" * (len(STRATA) + 1)]
        for st, ch in groups:
            ds = [d for d in details if d["caller"] == caller and man[d["run"]]["set"] == st and chem_class(man[d["run"]]) == ch
                  and d["scored"] and d["exp_af"] >= 0.02]
            if not ds:
                continue
            cells = []
            for name, f in STRATA:
                rows = [d for d in ds if f(d)]
                if name == "primer-edge" and not any(d["primer_edge_known"] for d in ds):
                    cells.append("n/a (no primer BED)")
                else:
                    cells.append(_frac(rows))
            sk = [d for d in ds if d["strand"] == "skewed"]
            lines.append(f"| {st} | {ch} | " + " | ".join(cells) + f" | {_frac(sk)} (of {sum(1 for d in ds if d['strand'] != 'n/a')} truth with a strand-resolved candidate) |")
        lines += ["", "### Allele-fraction error of the found truth (call AF / expected AF; expected >= 5%)", "",
                  "| set | chemistry | n | median ratio | median abs error |", "|---|---|---|---|---|"]
        for st, ch in groups:
            rs = [d["af_ratio"] for d in details if d["caller"] == caller and man[d["run"]]["set"] == st and chem_class(man[d["run"]]) == ch
                  and d["scored"] and d["found"] and d["exp_af"] >= 0.05 and d["af_ratio"] == d["af_ratio"]]
            if rs:
                lines.append(f"| {st} | {ch} | {len(rs)} | {statistics.median(rs):.2f} | {statistics.median(abs(x - 1) for x in rs):.2f} |")
        lines += ["", "### Per run", "",
                  "| run | set | chem | kind | depth | truth found/scored | false PASS SNV (<1% / 1-5% / >=5%) | false PASS indel (<1% / 1-5% / >=5%) | PASS >= 50% | wall s |",
                  "|---|---|---|---|---|---|---|---|---|---|"]
        for r in runs:
            if r["caller"] != caller:
                continue
            fs = " / ".join(str(int(r[f"false_snv_{c}"])) for c in ("<1%", "1-5%", ">=5%"))
            fi = " / ".join(str(int(r[f"false_indel_{c}"])) for c in ("<1%", "1-5%", ">=5%"))
            tr = f"{int(r['found_n'])}/{int(r['scored_n'])}" if r["scored_n"] else "-"
            lines.append(f"| {r['run']} | {r['set']} | {r['chemistry']} | {r['kind']} | {r['depth_x']:.0f} | {tr} | "
                         f"{int(r['false_snv'])} ({fs}) | {int(r['false_indel'])} ({fi}) | {int(r['fixed_pass'])} | {r['wall_s']} |")
        lines.append("")
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------- acceptance
def acceptance_md(base, cand, man, caller="minorcall"):
    """Per set: pure-control PASS calls and found truth, baseline against candidate."""
    rb, db, _ = load_results(base)
    rc, dc, _ = load_results(cand)
    lines = [f"## Acceptance: candidate against baseline ({caller})", "",
             "Rule: pure-control PASS calls must not rise at equal recall. Verdict per set: ACCEPT = pure PASS not up and found truth not down; "
             "REJECT = pure PASS up and found truth not up; REVIEW = pure PASS up with more truth found (read the exchange rate), or "
             "found truth down with fewer false calls. Recall is scored truth with expected AF >= 2%.", "",
             "| set | pure-control PASS base -> cand | other PASS in mixtures base -> cand | truth found (>= 2%) base -> cand | SNV | indel | verdict |",
             "|---|---|---|---|---|---|---|"]
    shared = {r["run"] for r in rb if r["caller"] == caller} & {r["run"] for r in rc if r["caller"] == caller}
    rb = [r for r in rb if r["run"] in shared]
    rc = [r for r in rc if r["run"] in shared]
    db = [d for d in db if d["run"] in shared]
    dc = [d for d in dc if d["run"] in shared]
    lines.insert(2, f"Compared on the {len(shared)} runs both folders have.")
    sets = list(dict.fromkeys(r["set"] for r in rb if r["caller"] == caller))
    tot_b = tot_c = 0
    for st in sets:
        def agg(runs, dets, f):
            return int(sum(r["false_snv"] + r["false_indel"] for r in runs if r["caller"] == caller and r["set"] == st and f(r)))
        pb, pc = agg(rb, db, lambda r: r["kind"] == "pure"), agg(rc, dc, lambda r: r["kind"] == "pure")
        mb, mc = agg(rb, db, lambda r: r["kind"] == "mixture"), agg(rc, dc, lambda r: r["kind"] == "mixture")
        key = lambda d: d["caller"] == caller and man[d["run"]]["set"] == st and d["scored"] and d["exp_af"] >= 0.02
        common = {d["run"] for d in dc if key(d)} & {d["run"] for d in db if key(d)}
        fb = [d for d in db if key(d) and d["run"] in common]
        fc = [d for d in dc if key(d) and d["run"] in common]
        nb, nc = int(sum(d["found"] for d in fb)), int(sum(d["found"] for d in fc))
        sb = [int(sum(d["found"] for d in fb if d["kind"] == k)) for k in ("snv", "indel")]
        sc = [int(sum(d["found"] for d in fc if d["kind"] == k)) for k in ("snv", "indel")]
        if pc > pb and nc <= nb:
            verdict = "REJECT"
        elif pc > pb:
            verdict = f"REVIEW (+{pc - pb} pure PASS for +{nc - nb} found)"
        elif nc < nb:
            verdict = f"REVIEW (-{nb - nc} found, {pb - pc} fewer pure PASS)"
        else:
            verdict = "ACCEPT"
        tot_b += pb
        tot_c += pc
        lines.append(f"| {st} | {pb} -> {pc} | {mb} -> {mc} | {nb} -> {nc} of {len(fb)} | {sb[0]} -> {sc[0]} | {sb[1]} -> {sc[1]} | {verdict} |")
    lines += ["", f"Total pure-control PASS calls: {tot_b} -> {tot_c}.", ""]
    return "\n".join(lines)
