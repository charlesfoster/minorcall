"""One function per caller configuration. Each runs the tool on one BAM and returns
(rows, commands): rows are dicts with chrom, pos, ref, alt, score (higher is more confident),
default (the record is in the tool's default output), af and dp. `commands` is every shell command
run, kept in provenance.json next to the output.

`default` is the operating point a user gets without tuning; the scorer applies the same
allele-fraction floors to the default calls of every caller. All records of the tool below its
own default thresholds are kept in the rows so threshold sweeps stay possible.
"""
import dataclasses
import datetime
import json
import math
import pathlib
import shutil

from .util import md5, sh, version

IVAR_DEFAULT_MIN_AF = 0.03   # iVar's -t default; its PASS column is the Fisher test
IVAR_FLOOR_AF = 0.0005       # report everything above this so curves reach low allele fractions
FREEBAYES_DEFAULT_MIN_AF = 0.01
LOW_FREQ = 0.001
DEFAULT_MIN_AF = 0.01        # VarScan's and VarDict's own default allele-fraction cutoff

@dataclasses.dataclass
class Job:
    sample: str
    bam: pathlib.Path
    ref: pathlib.Path
    out: pathlib.Path
    threads: int
    minorcall: str
    control: pathlib.Path = None     # negative control BAM, for minorcall_control


ROW_KEYS = ["chrom", "pos", "ref", "alt", "score", "default", "af", "dp"]


def vcf_records(path):
    """Yield (chrom, pos, ref, [alt], filter, info dict, fields) for each VCF data line."""
    for line in pathlib.Path(path).read_text().splitlines():
        if not line or line[0] == "#":
            continue
        f = line.split("\t")
        info = {}
        for item in f[7].split(";"):
            key, _, value = item.partition("=")
            info[key] = value
        yield f[0], int(f[1]), f[3], f[4].split(","), f[6], info, f


def row(chrom, pos, ref, alt, score, default, af, dp):
    return dict(chrom=chrom, pos=pos, ref=ref, alt=alt, score=score, default=bool(default),
                af=af, dp=dp)


def minorcall(job, control=False):
    cmds, vcf = [], job.out / "minorcall.vcf"
    # --keep-filtered keeps every candidate; the default call set is the PASS records.
    # Only AF, DP, PERR and FILTER are read, so any build that writes them can be scored.
    # Every dataset of this suite is Illumina.
    timing = sh(f"{job.minorcall} call --reference {job.ref} --bam {job.bam} --platform illumina --keep-filtered "
                f"--threads {job.threads} -q {f'--control {job.control}' if control else ''} --output {vcf}",
                cmds, timed=True)
    rows = []
    for chrom, pos, ref, alts, flt, info, _ in vcf_records(vcf):
        for alt, af, perr in zip(alts, info["AF"].split(","), info["PERR"].split(",")):
            rows.append(row(chrom, pos, ref, alt, -math.log10(max(float(perr), 1e-300)), flt == "PASS",
                            float(af), int(info["DP"])))
    return rows, cmds, timing


def minorcall_control(job):
    """minorcall with the dataset's negative control BAM; records seen in the control are not PASS."""
    return minorcall(job, control=True)


def _lofreq(job, name, orphan=False, viterbi=False, no_baq=False):
    cmds, out = [], job.out
    ref, bam = job.ref, job.bam
    for p in out.glob(f"{name}.*"):      # leftovers of an interrupted run (lofreq will not overwrite)
        p.unlink()
    prepared = out / f"{name}.prepared.bam"
    steps = []
    if viterbi:
        # LoFreq's recommended preparation: realign with the Viterbi HMM, sort, then add indel qualities
        realigned = out / f"{name}.viterbi.bam"
        steps.append(f"lofreq viterbi -f {ref} {bam} | samtools sort -@ {job.threads} -o {realigned} -")
        steps.append(f"samtools index {realigned}")
        bam = realigned
    steps.append(f"lofreq indelqual --dindel -f {ref} -o {prepared} {bam}")
    steps.append(f"samtools index {prepared}")
    prep = sh(" && ".join(steps), cmds, timed=True)
    use = (" --use-orphan" if orphan else "") + (" -B" if no_baq else "")

    def call(extra, vcf, timed=False):
        # call-parallel joins its chunks with `bcftools concat`, which fails when every chunk is
        # empty (a variant-free sample); fall back to one process.
        base = f"--call-indels -f {ref}{use} {extra}-o {vcf} {prepared}"
        try:
            return sh(f"lofreq call-parallel --pp-threads {job.threads} {base}", cmds, timed=timed), False
        except RuntimeError:
            return sh(f"lofreq call {base}", cmds, timed=timed), True

    default_vcf, all_vcf = out / f"{name}.default.vcf", out / f"{name}.all.vcf"
    timing, fell_back = call("", default_vcf, timed=True)
    call("--no-default-filter ", all_vcf)   # LoFreq's flag, not minorcall's
    default = {(c, p, r, a) for c, p, r, alts, flt, _, _ in vcf_records(default_vcf)
               if flt == "PASS" for a in alts}
    rows = []
    for chrom, pos, ref_, alts, _, info, f in vcf_records(all_vcf):
        for alt in alts:
            rows.append(row(chrom, pos, ref_, alt, float(f[5]), (chrom, pos, ref_, alt) in default,
                            float(info.get("AF", "nan")), int(info.get("DP", 0))))
    timing.update(single_process_fallback=fell_back, prep_wall_s=prep["wall_s"])
    for p in out.glob(f"{name}.*.bam*"):      # the prepared BAMs are as large as the input
        p.unlink()
    return rows, cmds, timing


def lofreq(job):
    return _lofreq(job, "lofreq")


def lofreq_orphan(job):
    return _lofreq(job, "lofreq_orphan", orphan=True)


def lofreq_B(job):
    """LoFreq as the devider authors run it: `lofreq call -B` (no BAQ), otherwise as `lofreq`."""
    return _lofreq(job, "lofreq_B", no_baq=True)


def lofreq_viterbi(job):
    return _lofreq(job, "lofreq_viterbi", orphan=True, viterbi=True)


MPILEUP = "samtools mpileup -aa -A -d 0 -B -Q 0"   # the pileup of ivar and varscan: no MAPQ filter
MPILEUP_MQ = MPILEUP + " -q 1"                      # `_mq` configurations: MAPQ-0 reads excluded


def ivar(job, mq=False):
    cmds, prefix = [], job.out / ("ivar_mq" if mq else "ivar")
    timing = sh(f"{MPILEUP_MQ if mq else MPILEUP} --reference {job.ref} {job.bam} | "
                f"ivar variants -p {prefix} -q 20 -t {IVAR_FLOOR_AF} -m 1 -r {job.ref}",
                cmds, timed=True)
    lines = pathlib.Path(f"{prefix}.tsv").read_text().splitlines()
    header = lines[0].split("\t")
    rows = []
    for line in lines[1:]:
        r = dict(zip(header, line.split("\t")))
        ref, alt = r["REF"], r["ALT"]
        if alt.startswith("+"):
            alt = ref + alt[1:]
        elif alt.startswith("-"):
            ref, alt = ref + alt[1:], ref
        af = float(r["ALT_FREQ"])
        rows.append(row(r["REGION"], int(r["POS"]), ref, alt, af,
                        r["PASS"] == "TRUE" and af >= IVAR_DEFAULT_MIN_AF, af,
                        int(float(r["TOTAL_DP"]))))
    return rows, cmds, timing


def ivar_mq(job):
    """`ivar` with MAPQ-0 reads left out of the pileup (`samtools mpileup -q 1`)."""
    return ivar(job, mq=True)


def freebayes(job):
    cmds, vcf = [], job.out / "freebayes.vcf"
    timing = sh(f"freebayes -f {job.ref} --ploidy 1 --pooled-continuous "
                f"--min-alternate-fraction {IVAR_FLOOR_AF} --min-alternate-count 2 "
                f"{job.bam} > {vcf}", cmds, timed=True)
    rows = []
    for chrom, pos, ref, alts, _, info, _ in vcf_records(vcf):
        dp = int(info.get("DP", 0))
        for alt, ao in zip(alts, info.get("AO", "0").split(",")):
            af = int(ao) / dp if dp else float("nan")
            # QUAL is 0 in pooled-continuous mode, so allele fraction ranks the candidates
            rows.append(row(chrom, pos, ref, alt, af, af >= FREEBAYES_DEFAULT_MIN_AF, af, dp))
    return rows, cmds, timing


def _varscan_run(job, cmds, vcf, args, mq=False):
    return sh(f"{MPILEUP_MQ if mq else MPILEUP} -f {job.ref} {job.bam} | "
              f"varscan mpileup2cns {args} --variants 1 --output-vcf 1 > {vcf} 2>/dev/null",
              cmds, timed=True)


def _varscan_records(vcf):
    for chrom, pos, ref, alts, _, _, f in vcf_records(vcf):
        s = dict(zip(f[8].split(":"), f[9].split(":")))
        yield chrom, pos, ref, alts[0], float(s["FREQ"].rstrip("%")) / 100, float(s["PVAL"]), int(s["DP"])


def varscan(job, mq=False):
    cmds = []
    recipe, default = job.out / "varscan.recipe.vcf", job.out / "varscan.default.vcf"
    # the usual low-frequency recipe gives the candidates; VarScan's own defaults
    # (min-var-freq 0.01, p-value 0.99, min-reads2 2, min-avg-qual 15, strand filter) give `default`
    timing = _varscan_run(job, cmds, recipe,
                          f"--min-var-freq {LOW_FREQ} --min-reads2 2 --p-value 0.05 --strand-filter 1", mq)
    timing["wall_s"] += _varscan_run(job, cmds, default, f"--min-var-freq {DEFAULT_MIN_AF}", mq)["wall_s"]
    defaults = {r[:4] for r in _varscan_records(default)}
    rows = {}
    for src in (recipe, default):
        for chrom, pos, ref, alt, af, pval, dp in _varscan_records(src):
            rows[(chrom, pos, ref, alt)] = row(chrom, pos, ref, alt, -math.log10(max(pval, 1e-300)),
                                               (chrom, pos, ref, alt) in defaults, af, dp)
    return list(rows.values()), cmds, timing


def varscan_mq(job):
    """`varscan` with MAPQ-0 reads left out of the pileup (`samtools mpileup -q 1`), as VarScan's
    somatic-workflow documentation recommends."""
    return varscan(job, mq=True)


def vardict(job):
    cmds, out = [], job.out
    # VarDict aborts a whole region on a read whose alignment begins or ends with an indel,
    # which primer clipping can leave behind; give it a BAM without those reads.
    clean, bed, vcf = out / "vardict.input.bam", out / "vardict.bed", out / "vardict.vcf"
    sh(f"samtools view -b -e 'cigar !~ \"^([0-9]+[HS])*[0-9]+[DIN]\" && "
       f"cigar !~ \"[0-9]+[DIN]([0-9]+[HS])*$\"' -o {clean} {job.bam} && samtools index {clean}", cmds)
    sh(f"awk -v OFS='\\t' '{{print $1, 0, $2, $1}}' {job.ref}.fai > {bed}", cmds)
    name = job.sample.replace(" ", "_")
    timing = sh(f"vardict-java -G {job.ref} -f {LOW_FREQ} -N {name} -b {clean} -c 1 -S 2 -E 3 -g 4 "
                f"-th {job.threads} {bed} 2>/dev/null | teststrandbias.R | "
                f"var2vcf_valid.pl -N {name} -E -f {LOW_FREQ} > {vcf}", cmds, timed=True)
    rows = []
    for chrom, pos, ref, alts, flt, info, _ in vcf_records(vcf):
        af = float(info["AF"])
        for alt in alts:
            if alt.startswith("<") or "[" in alt or "]" in alt or alt == "*":
                continue
            rows.append(row(chrom, pos, ref, alt, float(info.get("QUAL", 0)),
                            flt == "PASS" and af >= DEFAULT_MIN_AF, af, int(info["DP"])))
    clean.unlink()
    pathlib.Path(f"{clean}.bai").unlink(missing_ok=True)
    return rows, cmds, timing


CALLERS = {f.__name__: f for f in (minorcall, minorcall_control, lofreq, lofreq_orphan, lofreq_viterbi, ivar,
                                   freebayes, varscan, vardict, lofreq_B, ivar_mq, varscan_mq)}
# named comparator variants: only run when asked for with --callers, never in a dataset's default set
VARIANTS = ("lofreq_B", "ivar_mq", "varscan_mq")


def tool_versions(job):
    """Versions of the programs a caller uses, from the conda metadata of the active environment."""
    # a build's version string can be shared by several binaries: add a checksum
    versions = {"minorcall": f"{version(f'{job.minorcall} --version')} md5:{md5(job.minorcall)[:12]}"}
    exe = shutil.which("samtools")
    if exe:
        meta = pathlib.Path(exe).resolve().parent.parent / "conda-meta"
        for p in meta.glob("*.json"):
            d = json.loads(p.read_text())
            if d["name"] in ("samtools", "bcftools", "bwa", "lofreq", "ivar", "freebayes",
                             "varscan", "vardict-java", "openjdk", "r-base", "seqtk"):
                versions[d["name"]] = f"{d['version']} {d['build']}"
    return versions


def run_caller(name, job):
    """Run one caller on one job, writing rows.tsv and provenance.json into job.out. `name` is the
    caller configuration; job.out's folder name is the label results are scored under."""
    job.out.mkdir(parents=True, exist_ok=True)
    rows, cmds, timing = CALLERS[name](job)
    with open(job.out / "rows.tsv", "w") as h:
        h.write("\t".join(ROW_KEYS) + "\n")
        for r in rows:
            h.write("\t".join(str(r[k]) for k in ROW_KEYS) + "\n")
    # provenance.json is written last: its presence marks a finished run
    (job.out / "provenance.json").write_text(json.dumps({
        "caller": job.out.name, "control": str(job.control) if job.control else None, "configuration": name, "sample": job.sample, "bam": job.bam.name, "reference": job.ref.name,
        "tool_versions": tool_versions(job), "commands": cmds, "timing": timing,
        "candidates": len(rows), "default_calls": sum(r["default"] for r in rows),
        "date": datetime.datetime.now().isoformat(timespec="seconds"),
    }, indent=1))
    return rows
