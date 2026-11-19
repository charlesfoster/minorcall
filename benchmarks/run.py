#!/usr/bin/env python3
"""Run one benchmark dataset.

    python run.py <dataset> [--stage fetch|align|call|score|all] [--callers a,b] [--samples a,b]
                  [--minorcall PATH] [--threads N] [--jobs N]

Data live under $MINORCALL_BENCH_DATA/<dataset>/ (default benchmarks/work). Every stage skips
finished outputs, so an interrupted run resumes and adding a caller only runs that caller.
Writes results/<dataset>.tsv and results/<dataset>.md under the dataset folder.
"""
import argparse
import os
import pathlib
import re
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
env_bin = HERE / ".pixi" / "envs" / "default" / "bin"     # so `python run.py` works outside `pixi run`
if env_bin.is_dir():
    os.environ["PATH"] = f"{env_bin}{os.pathsep}{os.environ['PATH']}"

from minorbench import callers as C   # noqa: E402
from minorbench import score as S     # noqa: E402
from minorbench.datasets import REGISTRY   # noqa: E402
from minorbench.util import log, version   # noqa: E402

MAX_THREADS = 6


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("dataset", choices=sorted(REGISTRY))
    p.add_argument("--stage", choices=["fetch", "align", "call", "score", "all"], default="all")
    p.add_argument("--callers", help=f"comma list from: {', '.join(C.CALLERS)} (default: the dataset's set)")
    p.add_argument("--samples", help="comma list of sample names (default: all)")
    p.add_argument("--minorcall", default=str(HERE.parent / "target" / "release" / "minorcall"),
                   help="minorcall binary (use a frozen copy; default target/release/minorcall)")
    p.add_argument("--label", help="name of this minorcall build; its calls go to minorcall-<label> "
                   "(default: the commit in `minorcall --version`). Scoring covers every minorcall-* "
                   "folder unless --label is given")
    p.add_argument("--indel-match", help="comma list of exact, hap, event (default: exact,hap, plus event for datasets "
                   "that define events): how indels are matched to the truth; see README, Matching rule")
    p.add_argument("--split-mapq", action="store_true", help="also score unique and low-MAPQ (repeat) regions "
                   "separately: a position is repeat when fewer than half of its reads have MAPQ >= 20 "
                   "(samtools depth on the sample BAM, cached in <dataset>/cache/)")
    p.add_argument("--results-dir", help="write the score tables here instead of the dataset's results/ folder")
    p.add_argument("--threads", type=int, default=4, help=f"threads per tool (at most {MAX_THREADS})")
    p.add_argument("--jobs", type=int, default=1, help="(sample, caller) jobs run at once")
    a = p.parse_args()

    if a.threads > MAX_THREADS:
        p.error(f"--threads is capped at {MAX_THREADS}")
    ds = REGISTRY[a.dataset]
    callers = a.callers.split(",") if a.callers else ds.callers
    unknown = set(callers) - set(C.CALLERS)
    if unknown:
        p.error(f"unknown callers: {', '.join(sorted(unknown))}")
    label = a.label or (re.search(r"\((\w+)\)", version(f"{a.minorcall} --version")) or [None, "dev"])[1]
    samples = [s for s in ds.samples() if not a.samples or s["sample"] in a.samples.split(",")]
    stages = ["fetch", "align", "call", "score"] if a.stage == "all" else [a.stage]
    ds.prepare()

    if "fetch" in stages:
        ds.fetch()
    if "align" in stages:
        for s in samples:
            ds.align(s, a.threads)
    if "call" in stages:
        if not pathlib.Path(a.minorcall).exists() and "minorcall" in callers:
            p.error(f"minorcall binary not found: {a.minorcall}")
        folder = lambda c: f"{c}-{label}" if c.startswith("minorcall") else c
        controls = {s["sample"]: s for s in ds.samples()}
        jobs = [(s, c) for s in samples for c in callers
                if not (ds.calls(s, folder(c)) / "provenance.json").exists()
                and (c != "minorcall_control" or s.get("control", "-") != "-")]

        def run(sc):
            s, c = sc
            if (ds.calls(s, folder(c)) / "provenance.json").exists():   # finished by another run meanwhile
                return 0
            log(f"{ds.name}/{s['sample']}: {folder(c)}")
            try:
                ctl = s.get("control", "-")
                C.run_caller(c, C.Job(s["sample"], ds.bam(s), ds.ref(s), ds.calls(s, folder(c)), a.threads,
                                      a.minorcall, ds.bam(controls[ctl]) if ctl != "-" else None))
            except Exception as e:      # keep the other jobs going; the failed one reruns next time
                log(f"FAILED {s['sample']} {folder(c)}: {str(e)[:500]}")
                return 1
            return 0
        with ThreadPoolExecutor(a.jobs) as ex:
            failed = sum(ex.map(run, jobs))
        if failed:
            log(f"{failed} jobs failed")
    if "score" in stages:
        modes = a.indel_match.split(",") if a.indel_match else ["exact", "hap"] + (["event"] if ds.has_events() else [])
        if set(modes) - {"exact", "hap", "event"}:
            p.error("--indel-match takes exact, hap, event")
        score(ds, samples, callers + ([] if a.callers else ["minorcall_control"]), a.label, modes, a.results_dir, a.split_mapq)


def score(ds, samples, callers, label, modes, results_dir=None, split_mapq=False):
    """Score every caller folder found; "minorcall" and "minorcall_control" mean all builds found (or just --label's)."""
    calls_dir = ds.dir / "calls_suite"
    def folders(c):     # minorcall configurations: one folder per build label
        if not c.startswith("minorcall"):
            return [c]
        return [f"{c}-{label}"] if label else sorted({p.name for p in calls_dir.glob(f"*/{c}-*")})
    names = [n for c in callers for n in folders(c)]
    results = []
    for s in samples:
        region = S.LowMapq(ds.bam(s), ds.dir / "cache" / f"{s['sample']}.lowmq.tsv") if split_mapq else None
        calls = {}
        for c in names:
            if (ds.calls(s, c) / "provenance.json").exists():
                calls[c] = S.collapse(S.tsv(ds.calls(s, c) / "rows.tsv"), ds.truth_and_seqs(s)[1])
            else:
                log(f"missing {c} calls for {s['sample']}: skipped")
        for mode in modes:
            truth, _ = ds.truth_and_seqs(s, mode)
            for c, rows in calls.items():
                for r in S.score_sample(rows, truth, ds.cap(s), region=region):
                    results.append(dict(dataset=ds.name, sample=s["sample"], group=s["group"], caller=c,
                                        indel_match=mode, **r))
    out = pathlib.Path(results_dir) if results_dir else ds.dir / "results"
    out.mkdir(parents=True, exist_ok=True)
    S.write_tsv(out / f"{ds.name}.tsv", results)
    S.write_markdown(out / f"{ds.name}.md", ds.name, f"{ds.design} Truth: {ds.truth_desc}", results)
    log(f"wrote {out / (ds.name + '.md')}")


if __name__ == "__main__":
    main()
