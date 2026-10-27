# minorcall

`minorcall` is a standalone Rust library and CLI for **single-sample, low-frequency SNV and short-indel calling** from a reference FASTA and a coordinate-sorted, indexed BAM. The dev CLI writes VCF, BGZF VCF (`.vcf.gz`), or BCF and an optional audit JSON file. It does not infer haplotypes or alter `viralhap`.

The `main` branch retains the validated SNV baseline and now includes multithreaded experimental indels. `dev` adds CLI subcommands, context-homopolymer empirical v1 BI/BD calibration, terminal progress, native compressed VCF/BCF and stdout output, and PASS-only output by default. Internal calling automatically calibrates BI/BD when missing unless `--require-indelqual` is set; calibration does not create LoFreq `ai`/`ad` tags. Its SNV null model follows the central LoFreq 2.1.5 construction, with explicit differences in read handling, alignment quality, multiple testing, output semantics, and filters. Indel calling and calibration are conservative prototypes, not validated against LoFreq Dindel or biological performance. Neither branch claims LoFreq equivalence.

## Run

```sh
cargo build --release
./target/release/minorcall call \
  --reference ref.fa \
  --bam sorted.bam \
  --output calls.vcf \
  --sample SAMPLE
```

The BAM must have `.bai` or `.csi` and a `SO:coordinate` header. For calling, the FASTA need not have a `.fai`; the library reads and validates it directly. Contig names and lengths must agree. Contig IDs are restricted to ASCII letters, digits, underscore, dot, and hyphen. File output defaults to a sibling `calls.vcf.audit.json`, recording settings, test counts, candidate and PASS counts, and excluded observations. Standard output (`--output -`) has no audit by default; use `--audit audit.json` to request one. The output has `DP:AD:OD:AF`, without diploid `GT` or a phase set.

The CLI commands are `minorcall call` and `minorcall calibrate-indels`. Legacy invocation without a subcommand still means `call`. If `--output` is omitted, plain VCF streams to stdout. Output encoding is inferred from `.vcf.gz` or `.bcf`, otherwise plain VCF is used; `--output-format` can select `vcf`, `vcf-gz`, or `bcf` explicitly. For example:

```sh
minorcall call --reference ref.fa --bam sorted.bam --output calls.vcf.gz --threads 4
minorcall call --reference ref.fa --bam sorted.bam --output - --output-format bcf --audit calls.audit.json
minorcall call --reference ref.fa --bam sorted.bam --output candidates.vcf --no-default-filter
```

The default CLI emits PASS records only. `--no-default-filter` also emits filtered candidate records. Progress and summaries go to stderr; terminal progress appears when stderr is a terminal. `--quiet` hides progress and summaries.

Use `--targets targets.bed` to restrict calling and `--primers primer-mask.bed` to mask bases. Both are zero-based, half-open BED3 files. Primer intervals are masks, not inferred trimming. Use `--max-depth` to set a hard pileup limit; the command errors when this limit could truncate a column. Other options are shown by `minorcall --help`.

Use `--threads 4` to read independent indexed-BAM chunks in parallel. `--chunk-size 2000` is the default number of reference positions per task. Results are written in reference order, and at most twice the worker count of chunks are in flight. One thread remains the default because small viral genomes may not benefit from parallelism. The FASTA is still loaded in memory; each worker has its own indexed BAM reader and active-read cache.

The default alignment mode computes extended htslib BAQ on a private copy of each read. For a closer LoFreq comparison, prepare `lb` base-alignment qualities with the identified LoFreq release and select `lofreq-lb`:

```sh
lofreq alnqual -b sorted.bam ref.fa > sorted.lb.bam
samtools index sorted.lb.bam
./target/release/minorcall \
  --reference ref.fa --bam sorted.lb.bam --output calls.vcf \
  --alignment-mode lofreq-lb
```

If no usable `lb` qualities exist in this mode, the command fails and removes its partial VCF. A BAM with missing base or mapping qualities has those observations excluded; the audit JSON counts them.

For experimental short indels, enable `--call-indels`. The caller automatically estimates and fills missing `BI`/`BD` tags internally. This context-homopolymer empirical v1 calibration is conservative, but has not been validated against LoFreq Dindel and is not a substitute for technology-specific validation. It does not make `ai`/`ad` alignment-quality tags, which still need to come from `lofreq alnqual` for event reads:

```sh
samtools faidx ref.fa
lofreq indelqual --dindel -f ref.fa -o sorted.iq.bam sorted.bam
lofreq alnqual -b sorted.iq.bam ref.fa > sorted.iq.aq.bam
samtools index sorted.iq.aq.bam
./target/release/minorcall \
  --reference ref.fa --bam sorted.iq.aq.bam --output calls.vcf \
  --call-indels --alignment-mode lofreq-lb --threads 4
```

For explicit standalone calibration, use `calibrate-indels`; it requires an indexed reference (`.fai`) and indexed coordinate-sorted BAM and writes a calibrated, indexed BAM plus `OUTPUT.calibration.json` with context-bin counts and estimates (`--audit` overrides the JSON path). Internal calibration uses temporary indexed reference/BAM copies when needed and includes the estimates in the call audit. Use `--require-indelqual` with `call --call-indels` to require existing BI/BD and disable automatic filling. The caller uses BI/BD at the base preceding a CIGAR I/D event, never substitutes base quality, and excludes events without usable `ai`/`ad`. Missing values are counted in the audit JSON; a candidate with incomplete evidence receives `INDEL_QUALITY_INCOMPLETE`. `--max-indel-len` defaults to 50 and `--max-indel-shift` to 1000; longer events are skipped with an audit count, while a left shift beyond the configured window fails explicitly.

```sh
samtools faidx ref.fa
minorcall calibrate-indels --reference ref.fa --bam sorted.bam --output calibrated.bam
lofreq alnqual -b calibrated.bam ref.fa > calibrated.aq.bam
samtools index calibrated.aq.bam
minorcall call --reference ref.fa --bam calibrated.aq.bam --output indels.vcf.gz --call-indels
```

## Rust API

```rust
use minorcall::{call_to_vcf, CallerConfig};
use std::path::Path;

let mut config = CallerConfig::default();
config.threads = 4;
config.call_indels = true; // missing BI/BD auto-calibrated; ai/ad still required
config.emit_filtered = false; // match the CLI's PASS-only default
let summary = call_to_vcf(
    Path::new("ref.fa"),
    Path::new("sorted.iq.aq.bam"), // prepared as above
    Path::new("calls.vcf"),
    None, // target BED
    None, // primer mask BED
    "SAMPLE",
    &config,
)?;
println!("{} passing SNVs; {} passing indels", summary.pass_alleles, summary.indel_pass_alleles);
# Ok::<(), anyhow::Error>(())
```

The API has no external process dependency. The CLI uses `samtools` and `lofreq` only in example preprocessing and tests. Memory is proportional to the loaded reference, the capped pileup depth, each worker's active-read BAQ cache, and bounded chunk results. BCF output uses a temporary VCF on disk during conversion. It does not accumulate every read or every site. At the configured depth limit it errors rather than downsampling.

## Statistical and output policy

For each usable molecule at a site, the caller separately retains base-call error `Pb`, mapping error `Pm` (`MAPQ=0` uses LoFreq's 0.5 special case), and alignment error `Pa`. Their merged null error is

`Pe = 1 - (1-Pb)(1-Pm)(1-Pa)`.

For each ALT, its observed molecule count is tested against the Poisson-binomial tail of **all** usable molecules' individual `Pe` values. This matches LoFreq's conservative specific-base test construction, which uses the full merged error per trial rather than silently dividing it by three. The usual case is an exact dynamic-programming tail. When depth times ALT count exceeds 20 million updates, the caller reports a conservative Chernoff upper bound and marks an undecidable result `STAT_UNRESOLVED`.

The SNV Bonferroni factor is three times the number of callable A/C/G/T reference bases after target and primer masking. The indel factor is twice that number, for insertion and deletion event-type families. For each observed indel allele, the test uses the probability of **any** insertion or deletion event at its raw anchor, an upper bound for selecting that allele. BI/BD, mapping, and `ai`/`ad` alignment uncertainty contribute separately. This is conservative in multiallelic contexts and is **not** LoFreq's exact indel test. `PERR` is the null-tail probability or stated upper bound; it is conservatively floored at `1e-30` so BCF Float conversion does not underflow to zero. `PCORR` is its corrected value. The strand test is a two-sided Fisher exact test with a separate configurable `--strand-alpha` (default 0.001). `LOW_DEPTH`, `LOW_ALT`, `ERROR_TEST`, `STRAND_BIAS`, and `STAT_UNRESOLVED` are distinct filters. The CLI emits PASS records by default; `--no-default-filter` also emits filtered candidates.

The VCF uses one biallelic record per observed ALT, including when several ALTs occur at the same position. This lets a strong allele remain `PASS` when a separate noise allele fails. `DP` counts all usable molecules; `AD` (`Number=R`) counts REF and the listed ALT; `OD` counts other observed alleles, so `sum(AD)+OD=DP`; `AF` (`Number=A`) is ALT/DP. `AS_FILTER` repeats the allele-specific decision. `QUAL` is `.` because a sequencing-error null p-value is not the VCF probability that the variant assertion is wrong. `FILTER=PASS` means filters were applied and passed; `FILTER=.` is never emitted. `REF` is checked against the FASTA and `POS` is one-based. Ambiguous reference positions are skipped.

Indels are left normalized against the FASTA and padded with the preceding base; a leading event uses the following base. `RAWPOS` records the original one-based pileup anchor. If equivalent normalized events occur at several raw anchors, the representative record is filtered `ALIGNMENT_AMBIGUITY` rather than merging incomparable denominators. Terminal I/D events without a usable pileup anchor are not called. For an indel candidate, reference molecules must align through its right flank; reads ending at the anchor or inside a proposed deletion are excluded from that candidate's `DP`. `DP` and `AF` refer to the raw anchor's eligible molecules, so equivalent normalized records can have different raw-depth semantics. Mixed viral populations do not receive synthetic diploid genotypes or phase sets. Local haplotypes belong in a separate inference output.

## Compatibility and intentional differences

| Area | LoFreq 2.1.5 | minorcall dev |
| --- | --- | --- |
| SNV evidence | Base, mapping, LoFreq BAQ; optional source quality | Base, mapping, htslib BAQ by default or LoFreq `lb`; no source quality |
| Error test | Poisson-binomial with early stopping/approximations | Exact tail under work budget, conservative bound beyond it |
| Multiplicity | Dynamic or supplied Bonferroni factor | Fixed three times callable reference bases |
| Strand filtering | LoFreq post-call filter and correction options | Per-ALT Fisher test at fixed threshold |
| Overlapping mates | Native pileup counts both in tested fixture | Same-QNAME/read-group overlapping mates count once; disagreement abstains |
| Missing base Q=255 | Installed LoFreq warned and capped it to Q93 in tested fixture | Observation excluded and counted |
| Output | Historically puts null-test Phred in QUAL; may use `FILTER=.` for raw calls | VCFv4.5, `QUAL=.`, null test in INFO, explicit PASS/failed filters |
| Indels | Optional when BI/BD and alignment qualities are available | Experimental, internal empirical BI/BD calibration or supplied values plus `ai`/`ad` required for support; event-type test; left-normalized VCF |

The default thresholds also differ: `minorcall` uses minimum MAPQ 20, base Q 10, depth 10, ALT molecules 2, and family-wise alpha 0.05. Differential runs set matching LoFreq thresholds and a fixed Bonferroni factor where stated. See [baseline validation evidence](docs/validation.md), [dev validation evidence](docs/dev_validation.md), the [supplied real-sample comparison](docs/real_sample_comparison.md), and [source/licensing provenance](docs/provenance.md).

`viralhap` remains separate. The inspected `viralhap` 0.1.0 currently discovers its own candidates and does not expose an external VCF input; no behavior there was replaced. A generic downstream VCF consumer can use `minorcall` PASS records. Adding VCF input to `viralhap` would require a separate validation step for any caller's VCF.

## Verify and convert

```sh
cargo test --offline
python3 -m unittest discover -s tests -p 'test_*.py'
python3 benchmarks/run_sweep.py benchmarks/reproduced
python3 benchmarks/validate_outputs.py benchmarks/reproduced
bcftools norm -f ref.fa -c e calls.vcf -Ov -o normalized.vcf
bcftools view -Oz -o calls.vcf.gz calls.vcf
bcftools view -Ob -o calls.bcf calls.vcf
```

The workspace reserves `.git`, so this repository stores its Git data in `.minorcall-git`. On `dev`, use `./git-minorcall status`, `./git-minorcall switch main`, and `./git-minorcall switch dev`. The metadata directory is ignored and stays in this working directory; for a normal clone, Git will use an ordinary `.git` directory.

`benchmarks/run_sweep.py` requires the installed `lofreq`, `samtools`, and `bcftools`. `minorcall` itself requires none of these executables. For publication, MIT is proposed for the crate; see [LICENSE](LICENSE). No LoFreq C files or bundled third-party source were copied into this crate.
