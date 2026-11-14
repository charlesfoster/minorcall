# Benchmark suite

One command per dataset, pinned comparators, one scorer. Reads, BAMs, calls and results live
outside the repository; only truth files and small metadata are tracked (`datasets/`).

## Install

```sh
cd benchmarks
pixi install            # osx-arm64 and linux-64; every tool is pinned in pixi.lock
```

Pinned: samtools 1.21, bcftools 1.21, bwa 0.7.19, ART 2016.06.05, seqtk 1.5, LoFreq 2.1.5, iVar 1.4.4,
FreeBayes 1.3.10, VarScan 2.4.6, VarDict-java 1.8.4 (with R 4.4.2 and OpenJDK 25), Python 3.11.
`run.py` puts `.pixi/envs/default/bin` on `PATH` itself, so `python run.py ...` works with or without `pixi run`.

## Run

```sh
export MINORCALL_BENCH_DATA=/path/to/data      # default: benchmarks/work
pixi run python run.py cleanplex --minorcall /path/to/minorcall --label mybuild --threads 4 --jobs 2
pixi run python ci_smoke.py --minorcall /path/to/minorcall     # no downloads, about 30 s
```

`run.py <dataset> --stage fetch|align|call|score|all` (default `all`). Every stage skips finished
outputs, so an interrupted run resumes and `--callers` adds a caller to existing results.
`--samples a,b` restricts the samples; `--threads` is per tool (at most 6), `--jobs` runs that many
(sample, caller) jobs at once.

Use a frozen copy of the binary, not `target/release`. `--label` names the build: its calls go to
`minorcall-<label>` (default: the commit in `minorcall --version`), and scoring covers every
`minorcall-*` folder found, so several builds appear side by side in one table; `--label` with
`--stage score` restricts it to one build. The minorcall wrapper reads only AF, DP, PERR and FILTER
from the VCF and passes no indel flags.

## Data layout

```
$MINORCALL_BENCH_DATA/<dataset>/
  fq/ bam/ ref/            reads, BAMs (<sample>.bam), references and primer BEDs
  calls_suite/<sample>/<caller>/{rows.tsv,provenance.json,...}
  results/<dataset>.md  results/<dataset>.tsv
```

`provenance.json` holds the exact command lines, the version of every tool (conda build) and the
timing of that run; its presence marks a finished run. `<dataset>.tsv` has one row per sample x
caller x indel-matching mode x floor: `tp, truth_n, tp_indel, truth_indel, errors_snv, errors_indel`
and `tp_any` (truth present anywhere among the caller's candidates, filtered or not).
A data folder that already holds `fq/` and `bam/` under the dataset's names is reused as is.

## Datasets

| name | role | reads | design | truth |
|---|---|---|---|---|
| `cleanplex` | tuning | PRJNA681574 | CleanPlex SARS-CoV-2 panel, 2x150, about 4,000x; Twist controls 1 and 4 at 1, 2.5, 5, 10% in control 2, 2 replicates each, plus 2 pure control 2 | 11 variants from the controls' genomes (7 + 3 SNVs, one 10 bp deletion); control 2 is the reference |
| `twist_mix` | tuning | PRJNA737419 | ARTIC v3, 40,000-70,000x; Twist 15 (B.1.1.7) in Twist 3 at 1:4 to 1:64 (5 runs) plus 2 pure Twist 15 | 29 SNVs fixed in both pure replicates, 3 deletions by event; errors are calls below 50% that are not fixed differences |
| `hcmv` | tuning | PRJEB32127 | HCMV strain mixtures (AD169 or Merlin with TB40/E at 1:10, 1:50) plus pure controls, 2x300; bwa `-k 31`, duplicates removed | the authors' MUMmer differences (3,486 and 4,028 variants); in pure controls only calls below 50% are errors |
| `flu` | tuning | PRJNA865369 | synthetic influenza mixtures, 40 runs, 0.4-50% variants, PB2/HA/NA, data-derived reference | 43 SNVs per run; unsupported and unexplained sites ignored; indel errors are upper bounds |
| `heldout_cleanplex`, `heldout_twist_artic`, `heldout_hcmv` | heldout | PRJNA681574, PRJNA737419, PRJEB32127 | other mixtures, copy numbers and dilutions of the same designs, read from `$MINORCALL_BENCH_DATA/heldout/<name>/` (`fq/ bam/ ref/` as above) | independent truth (C1 / C1+C4 sets; Twist 15 differences from `bcftools` on the pure runs; the HCMV MUMmer set). Never used to choose settings; a dataset whose `datasets/heldout_<name>/samples.tsv` is missing stops with a message |

Alignment follows each dataset's own pipeline (`datasets.py`): `twist_mix` read 2 is
reverse-complemented (the deposited mates share one orientation), CleanPlex and ARTIC primers are
clipped with `samtools ampliconclip --both-ends --hard-clip`, HCMV uses `bwa mem -k 31` and
`samtools markdup -r`. FreeBayes takes hours per sample at ARTIC depth, so `twist_mix` leaves it
out of its default callers, and `hcmv` leaves out FreeBayes and the two LoFreq variants for amplicon
artefacts (LoFreq alone needs hours per sample on 250 kb); `--callers` can add them. The `twist_mix` SNV list was derived from
minorcall's own calls on the pure replicates; it is frozen in `datasets/twist_mix/truth.tsv`.

To add a dataset: a folder `datasets/<name>/` with `samples.tsv` (`sample, run, group, ref, truth`),
the truth TSV (`chrom, pos, ref, alt`), the reference FASTA and optional `ignore.tsv`
(`chrom, start, end, ref, alt`; `*` matches any allele), `events.tsv`, primer BED; then one
`add(Dataset(...))` call in `minorbench/datasets.py`.

## Matching rule

Calls and truth are left-normalised with the same python code; multi-base substitutions are split into
SNVs; a call is a true positive only on an exact `(chrom, pos, ref, alt)` match. RTG vcfeval is not
used (it mis-scores mixtures). Allele-fraction floors none, 0.5, 1, 2, 3 and 5% are applied to the
default calls of every caller identically; an error is a default call above the floor that is not
truth, not in `ignore.tsv`, and below the dataset's cap (0.5 in `twist_mix` and in `hcmv` controls).
Where a dataset defines events (`twist_mix`: three deletions the aligner writes several ways),
indels are scored twice, `indel_match` = `exact` (one listed allele) and `event` (a deletion of the
right size inside the event window); other datasets use exact matching only.
Only compare callers at the same floor: iVar, FreeBayes, VarScan and VarDict cannot report below
their own default cutoffs.

## Callers

All run with `default` = the tool's own default output; all candidates are kept in `rows.tsv`.

| name | configuration |
|---|---|
| `minorcall` | `call --no-default-filter`; default = FILTER PASS |
| `minorcall_control` | as `minorcall` plus `--control BAM`, for samples that have a negative control (`control` column of `samples.tsv`: CleanPlex mixtures use `vf0_1`, `vf0_1` uses `vf0_2`; HCMV mixtures use the pure dominant strain of the pair); not in any default set, so ask for it with `--callers minorcall_control`. Folders are `minorcall_control-<label>` |
| `lofreq` | `indelqual --dindel`, `call-parallel --call-indels`, default filters |
| `lofreq_orphan` | as `lofreq` plus `--use-orphan` (the default drops reads not flagged as proper pairs, which loses whole amplicons on CleanPlex) |
| `lofreq_viterbi` | `viterbi`, sort, `indelqual --dindel`, `call-parallel --call-indels --use-orphan`. Viterbi realignment runs (it strips the MC/MD/NM/AS tags) but changes no alignment in the primer-clipped CleanPlex BAMs, so its calls equal `lofreq_orphan`'s there |
| `ivar` | `samtools mpileup -aa -A -d 0 -B -Q 0 \| ivar variants -q 20 -t 0.0005`; default = PASS and AF >= 3% |
| `freebayes` | `--ploidy 1 --pooled-continuous --min-alternate-fraction 0.0005 --min-alternate-count 2`; default = AF >= 1% |
| `varscan` | same mpileup `\| varscan mpileup2cns --min-var-freq 0.001 --min-reads2 2 --p-value 0.05 --strand-filter 1`; default = VarScan's own defaults at `--min-var-freq 0.01` |
| `vardict` | `vardict-java -f 0.001 \| teststrandbias.R \| var2vcf_valid.pl -f 0.001`; default = PASS and AF >= 1%; reads whose CIGAR starts or ends with an indel are removed first (VarDict aborts on them) |
