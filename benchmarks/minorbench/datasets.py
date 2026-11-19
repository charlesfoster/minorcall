"""Dataset registry: where the samples come from, how to align them and how to judge calls.

A dataset is a folder `benchmarks/datasets/<name>/` with
  samples.tsv  sample, run (ENA accession), group, ref (FASTA name), truth (file name, or - for none)
  truth*.tsv   chrom, pos, ref, alt [, id]         exact truth alleles
  events.tsv   id, chrom, start, end, kind, size   optional: truth judged by event, not by allele
  ignore.tsv   chrom, start, end, ref, alt         optional: alleles/sites/regions that are neither
                                                   truth nor errors (`*` in ref/alt = any allele)
  unsupported.tsv  sample, chrom, pos, ref, alt, reason
                                                   optional: truth indels no read carries or that are
                                                   not minor; kept in the truth, counted separately
plus the reference FASTA and primer BED it needs (a file missing there is looked up in
`benchmarks/datasets/`), and one `add(Dataset(...))` call below. Data live under
$MINORCALL_BENCH_DATA/<dir>/{fq,bam,ref,calls_suite,results}.
"""
import csv
import dataclasses
import os
import pathlib
import shutil
import subprocess
import urllib.request
from concurrent.futures import ThreadPoolExecutor

from . import callers as callers_mod
from .score import Truth
from .util import index_reference, log, md5, read_fasta, sh

BENCH = pathlib.Path(__file__).resolve().parent.parent
TRACKED = BENCH / "datasets"
ALL_CALLERS = [c for c in callers_mod.CALLERS if c not in callers_mod.VARIANTS]
ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run"
       "&fields=fastq_ftp,fastq_bytes,fastq_md5&format=tsv")


def data_root():
    return pathlib.Path(os.environ.get("MINORCALL_BENCH_DATA", BENCH / "work")).resolve()


@dataclasses.dataclass
class Dataset:
    name: str
    role: str                        # "tuning": used to choose settings; "heldout": never tuned on
    design: str                      # one line for the reports
    accession: str                   # ENA project of the reads
    truth_desc: str                  # one line: where the truth comes from
    clip: str = None                 # primer BED (in the dataset folder) clipped with samtools ampliconclip
    rc_read2: bool = False           # reverse-complement read 2 before aligning
    bwa_args: str = ""
    fixmate: bool = True
    dedup: bool = False              # remove duplicates (samtools markdup -r)
    callers: list = dataclasses.field(default_factory=lambda: list(ALL_CALLERS))
    error_cap: float = float("inf")  # calls at or above this allele fraction are never errors
    control_cap: float = float("inf")  # the same, in samples without truth (pure controls)
    dirname: str = None              # folder under the data root, if not the dataset name
    fqdir: str = "fq"

    def __post_init__(self):
        assert self.role in ("tuning", "heldout")

    @property
    def dir(self):
        return data_root() / (self.dirname or self.name)

    def samples(self):
        path = TRACKED / self.name / "samples.tsv"
        if not path.exists():
            raise SystemExit(f"{self.name}: no metadata yet. Put samples.tsv (sample, run, group, ref, truth) and the "
                             f"truth files in benchmarks/datasets/{self.name}/ once the data are assembled.")
        with open(path) as h:
            return list(csv.DictReader(h, delimiter="\t"))

    def tracked(self, fname):
        for p in (TRACKED / self.name / fname, TRACKED / fname):
            if p.exists():
                return p
        raise FileNotFoundError(f"{fname} is not under benchmarks/datasets/{self.name}/")

    def ref(self, s):
        return self.dir / "ref" / s["ref"]

    def fq(self, s, mate):
        return self.dir / self.fqdir / f"{s['sample']}_{mate}.fastq.gz"

    def bam(self, s):
        return self.dir / "bam" / f"{s['sample']}.bam"

    def calls(self, s, caller):
        """Folder of one caller's output; `caller` is its label (minorcall builds: minorcall-<label>)."""
        return self.dir / "calls_suite" / s["sample"] / caller

    def has_events(self):
        return (TRACKED / self.name / "events.tsv").exists()

    def cap(self, s):
        return self.control_cap if s["truth"] == "-" else self.error_cap

    def truth_and_seqs(self, s, indel_match="exact"):
        seqs = read_fasta(self.ref(s))
        optional = lambda f: self.tracked(f) if (TRACKED / self.name / f).exists() else None
        has_truth = s["truth"] != "-"
        truth = Truth(seqs, self.tracked(s["truth"]) if has_truth else None, optional("ignore.tsv"),
                      optional("events.tsv") if has_truth else None, indel_match,
                      optional("unsupported.tsv") if has_truth else None, s["sample"])
        return truth, seqs

    def prepare(self):
        """Create the folders, put the reference and primer files in ref/ and index the references."""
        for d in (self.fqdir, "bam", "ref", "calls_suite", "results"):
            (self.dir / d).mkdir(parents=True, exist_ok=True)
        refs = sorted({s["ref"] for s in self.samples()})
        for name in refs + ([self.clip] if self.clip else []):
            dest = self.dir / "ref" / name
            if not dest.exists():              # a data folder that already has them is left alone
                shutil.copy(self.tracked(name), dest)
        for name in refs:
            index_reference(self.dir / "ref" / name)

    # ---- fetch
    def fetch(self, threads=6):
        self.prepare()
        todo = [(s, m) for s in self.samples() for m in (1, 2) if not self.fq(s, m).exists()]
        if not todo:
            return
        with ThreadPoolExecutor(threads) as ex:
            runs = sorted({s["run"] for s, _ in todo})
            urls = dict(zip(runs, ex.map(ena_files, runs)))
            list(ex.map(lambda t: download(urls[t[0]["run"]][t[1] - 1], self.fq(*t)), todo))

    # ---- align
    def align(self, s, threads):
        bam, ref = self.bam(s), self.ref(s)
        if pathlib.Path(f"{bam}.bai").exists():
            return
        fq1, fq2 = self.fq(s, 1), self.fq(s, 2)
        if self.rc_read2:     # some depositions store read 2 in read 1's orientation
            rc = fq2.with_name(f"{s['sample']}_2rc.fastq.gz")
            if not rc.exists():
                sh(f"seqtk seq -r {fq2} | gzip -1 > {rc}.part && mv {rc}.part {rc}")
            fq2 = rc
        t = threads
        stages = [f"bwa mem -t {t} {self.bwa_args} -R '@RG\\tID:{s['sample']}\\tSM:{s['sample']}' "
                  f"{ref} {fq1} {fq2} 2>{bam.with_suffix('.bwa.log')}"]
        if self.fixmate:
            stages.append("samtools fixmate -m -u - -")
        if self.clip or self.dedup:
            stages.append(f"samtools sort -@ {t} -u -")
        if self.clip:
            stages.append(f"samtools ampliconclip -b {self.dir / 'ref' / self.clip} --both-ends "
                          f"--hard-clip -u - 2>/dev/null")
        stages.append(f"samtools sort -@ {t} -u - | samtools markdup -r -@ {t} - {bam}" if self.dedup
                      else f"samtools sort -@ {t} -o {bam} -")
        log(f"aligning {self.name}/{s['sample']}")
        try:
            sh(" | ".join(stages))
            sh(f"samtools index {bam}")
        except Exception:
            bam.unlink(missing_ok=True)
            raise


def ena_files(run):
    """HTTPS URLs, sizes and md5s of a run's FASTQ files, from the ENA portal."""
    with urllib.request.urlopen(ENA.format(run), timeout=60) as r:
        row = r.read().decode().splitlines()[1].split("\t")
    return list(zip(["https://" + u for u in row[0].split(";")], map(int, row[1].split(";")), row[2].split(";")))


def download(info, dest, tries=40):
    url, size, digest = info
    part = dest.with_name(dest.name + ".part")
    for _ in range(tries):
        have = part.stat().st_size if part.exists() else 0
        if have == size:
            break
        if have > size:
            part.unlink()
        subprocess.run(["curl", "-s", "-f", "-C", "-", "-m", "240", "-o", str(part), url])
    if not part.exists() or part.stat().st_size != size or md5(part) != digest:
        raise RuntimeError(f"download of {dest.name} did not complete or failed its md5 check")
    part.rename(dest)


REGISTRY = {}


def add(ds):
    REGISTRY[ds.name] = ds


add(Dataset(
    "cleanplex", "tuning",
    "CleanPlex SARS-CoV-2 panel, MiSeq 2x150, ~4,000x: Twist controls 1 and 4 at nominal 1%, 2.5%, 5%, 10% "
    "in control 2 (the reference), two replicates per level, plus two pure control 2 runs.",
    "PRJNA681574 (Kubik et al. 2021)",
    "11 variants from the controls' own genomes (7 control 4 SNVs, 3 control 1 SNVs, one 10 bp control 1 deletion); "
    "control 2 equals the reference, so every other call is an error.",
    clip="primers.bed"))

add(Dataset(
    "twist_mix", "tuning",
    "ARTIC v3 amplicons, 40,000-70,000x: Twist control 15 (B.1.1.7) diluted into Twist control 3 at 1:4 to 1:64 "
    "plus two undiluted control 15 replicates.",
    "PRJNA737419",
    "29 SNVs fixed (>= 90%) in both pure control 15 replicates, plus the three B.1.1.7 deletions judged by event; "
    "errors are calls below 50% that are not fixed differences. The SNV list was derived from minorcall's own "
    "calls on the pure replicates and is frozen in truth.tsv.",
    clip="primers.bed", rc_read2=True, error_cap=0.5, control_cap=0.5,
    # FreeBayes takes hours per sample at this depth; lofreq_viterbi equals lofreq_orphan on clipped
    # amplicon BAMs and costs another 15 min per sample (add either with --callers)
    callers=[c for c in ALL_CALLERS if c not in ("freebayes", "lofreq_viterbi")]))

add(Dataset(
    "hcmv", "tuning",
    "HCMV strain mixtures, MiSeq 2x300: AD169 and Merlin each mixed with TB40/E at 1:10 and 1:50, plus the pure "
    "dominant strain; reads aligned with bwa mem -k 31 and duplicates removed, as in the paper.",
    "PRJEB32127 (Deng et al. 2021)",
    "the authors' MUMmer strain differences against the pure-strain assembly (3,486 and 4,028 variants); in pure "
    "controls only calls below 50% are errors.",
    bwa_args="-k 31", dedup=True, control_cap=0.5,
    # LoFreq alone needs hours per sample on 250 kb at this depth, and the LoFreq variants for amplicon
    # artefacts (orphan, viterbi) and FreeBayes are not informative on this whole-genome library
    callers=["minorcall", "lofreq", "ivar", "varscan", "vardict"]))

add(Dataset(
    "flu", "tuning",
    "Synthetic influenza mixtures, MiSeq, 40 runs: wild-type and variant RNA at 0.4-50% variant frequency, "
    "10^3-10^7 copies (PB2, HA, NA); data-derived 8-segment reference.",
    "PRJNA865369",
    "43 SNVs per run whose alternate allele is seen at >= 10% in the 50% mixtures; sites with unexplained "
    "variants and the unsupported truth sites are ignored. The truth design lists SNVs only, so indel errors are "
    "upper bounds.",
    fixmate=False, dirname="flu_eval", fqdir="fastq",
    callers=[c for c in ALL_CALLERS if c != "freebayes"]))      # ~50,000x on 13 kb: minutes per run


# Held-out datasets: assembled separately under $MINORCALL_BENCH_DATA/heldout/<name>/ with the same
# fq/ bam/ ref/ layout. Their samples.tsv and truth files are copied into benchmarks/datasets/heldout_<name>/
# once they exist; until then selecting one stops with a message saying so.
add(dataclasses.replace(
    REGISTRY["cleanplex"], name="heldout_cleanplex", role="heldout", dirname="heldout/cleanplex",
    design="Held-out CleanPlex runs (same panel and controls, other mixtures and copy numbers).",
    accession="PRJNA681574"))
add(dataclasses.replace(
    REGISTRY["twist_mix"], name="heldout_twist_artic", role="heldout", dirname="heldout/twist_artic",
    design="Held-out dilutions of the Twist 15 / Twist 3 ARTIC v3 series.", accession="PRJNA737419",
    truth_desc="29 SNVs fixed (>= 90%) in both of this set's pure control 15 replicates, from bcftools "
               "mpileup/call (no caller under test), plus the three B.1.1.7 deletions judged by event; errors "
               "are calls below 50% that are not fixed differences. The 29 SNVs equal the tuning set's."))
add(dataclasses.replace(
    REGISTRY["hcmv"], name="heldout_hcmv", role="heldout", dirname="heldout/hcmv",
    design="Held-out HCMV strain mixtures (other ratios and pure controls).", accession="PRJEB32127"))
