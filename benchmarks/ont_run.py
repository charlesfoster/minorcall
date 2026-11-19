#!/usr/bin/env python3
"""Frozen Oxford Nanopore benchmark (tuning data only; see minorbench/ont.py and datasets/ont/manifest.tsv).

    export MINORCALL_BENCH_DATA=~/Programs/minorcall-benchmarks        # where the BAMs listed in the manifest live
    python ont_run.py all --subset quick --minorcall /path/to/frozen/minorcall --label mybuild --out OUT
    python ont_run.py all --subset full  --minorcall ... --label mybuild --out OUT
    python ont_run.py compare BASE_OUT CAND_OUT            # acceptance summary: pure-control PASS must not rise at equal recall

stages: prepare (downsamples and missing alignments, once), call, score, summary, all (default). Finished calls are skipped.
`minorcall_control` is run wherever the manifest names a control; stored Clair3 VCFs (clair_cmp) are scored where they exist
(`--callers minorcall,minorcall_control,clair3_default,clair3_low`).
"""
import argparse
import pathlib
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from minorbench import ont   # noqa: E402
from minorbench.util import log   # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("stage", choices=["prepare", "call", "score", "summary", "all", "compare"])
    p.add_argument("dirs", nargs="*", help="compare: BASE_OUT CAND_OUT")
    p.add_argument("--subset", choices=["quick", "full"], default="quick")
    p.add_argument("--runs", help="comma list of run ids (overrides --subset)")
    p.add_argument("--sets", help="comma list of sets: " + ", ".join(sorted({r['set'] for r in ont.manifest().values()})))
    p.add_argument("--minorcall", default=str(HERE.parent / "target" / "release" / "minorcall"))
    p.add_argument("--label", default="dev", help="name of the build (folders calls/<run>/<caller>-<label>)")
    p.add_argument("--out", default=None, help="output folder (default: $MINORCALL_BENCH_DATA/ont_suite/out-<label>)")
    p.add_argument("--callers", default="minorcall,minorcall_control", help="minorcall, minorcall_control, clair3_default, clair3_low")
    p.add_argument("--threads", type=int, default=3)
    p.add_argument("--jobs", type=int, default=2, help="runs called at once (threads x jobs <= 6)")
    p.add_argument("--indel-match", choices=["hap", "exact"], default="hap")
    a = p.parse_args()
    man = ont.manifest()
    if a.stage == "compare":
        if len(a.dirs) != 2:
            p.error("compare takes BASE_OUT CAND_OUT")
        print(ont.acceptance_md(a.dirs[0], a.dirs[1], man))
        return
    if a.threads * a.jobs > 6:
        p.error("threads x jobs is capped at 6")
    out = pathlib.Path(a.out) if a.out else ont.data_root() / "ont_suite" / f"out-{a.label}"
    ids = ont.select(a.subset, a.runs.split(",") if a.runs else None, a.sets.split(",") if a.sets else None)
    callers = a.callers.split(",")
    stages = ["prepare", "call", "score", "summary"] if a.stage == "all" else [a.stage]
    log(f"{len(ids)} runs ({a.subset}): {', '.join(ids)}")
    if "prepare" in stages:
        ont.prepare(man, ids)
    if "call" in stages:
        binary = pathlib.Path(a.minorcall)
        if not binary.exists():
            p.error(f"minorcall binary not found: {binary}")
        jobs = [(i, c) for i in ids for c in callers if c in ("minorcall", "minorcall_control") and man[i]["kind"] != "control"
                and (c == "minorcall" or man[i]["control"] != "-")]
        with ThreadPoolExecutor(a.jobs) as ex:
            list(ex.map(lambda ic: ont.call_one(man, ic[0], ic[1], binary, a.label, out, a.threads), jobs))
    if "score" in stages:
        ont.score_all(man, ids, out, callers, a.label, a.indel_match)
    if "summary" in stages:
        md = ont.summary_md(out, man, f"ONT benchmark, build {a.label} ({a.subset})")
        (out / "results" / "summary.md").write_text(md)
        log(f"wrote {out / 'results' / 'summary.md'}")


if __name__ == "__main__":
    main()
