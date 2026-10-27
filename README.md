# minorcall

`minorcall` is a standalone Rust library and CLI for **single-sample, low-frequency SNV calling** from a reference FASTA and a coordinate-sorted, indexed BAM. It writes a plain VCFv4.5 and an audit JSON file. It does not infer haplotypes or alter `viralhap`.

This is a narrow first release. Its SNV null model reproduces the central LoFreq 2.1.5 construction, with explicit differences in read handling, alignment-quality calculation, multiple testing, output semantics, and filters. It is **not** a claim of LoFreq equivalence or improved clinical/biological performance. No indel calls are emitted.

## Run

```sh
cargo build --release
./target/release/minorcall \
  --reference ref.fa \
  --bam sorted.bam \
  --output calls.vcf \
  --sample SAMPLE
```

The BAM must have `.bai` or `.csi` and a `SO:coordinate` header. The FASTA need not have a `.fai`; the library reads and validates it directly. Contig names and lengths must agree. Contig IDs are restricted to ASCII letters, digits, underscore, dot, and hyphen so the VCF header needs no ambiguous escaping. `calls.vcf.audit.json` records the settings, number of tests, candidate and PASS counts, and excluded observations by reason. The output VCF has a sample column with `DP:AD:OD:AF`, without a diploid `GT` or a phase set.

Use `--targets targets.bed` to restrict calling and `--primers primer-mask.bed` to mask bases. Both are zero-based, half-open BED3 files. Primer intervals are masks, not inferred trimming. Use `--max-depth` to set a hard pileup limit; the command errors when this limit could truncate a column. Other options are shown by `minorcall --help`.

The default alignment mode computes extended htslib BAQ on a private copy of each read. For a closer LoFreq comparison, prepare `lb` base-alignment qualities with the identified LoFreq release and select `lofreq-lb`:

```sh
lofreq alnqual -b sorted.bam ref.fa > sorted.lb.bam
samtools index sorted.lb.bam
./target/release/minorcall \
  --reference ref.fa --bam sorted.lb.bam --output calls.vcf \
  --alignment-mode lofreq-lb
```

If no usable `lb` qualities exist in this mode, the command fails and removes its partial VCF. A BAM with missing base or mapping qualities has those observations excluded; the audit JSON counts them. `--call-indels` fails with an explicit limitation. LoFreq indel calling requires `BI`/`BD` indel qualities (often added with `lofreq indelqual --dindel`) and defensible indel-alignment uncertainty; base quality is never substituted for indel quality here.

## Rust API

```rust
use minorcall::{call_to_vcf, CallerConfig};
use std::path::Path;

let config = CallerConfig::default();
let summary = call_to_vcf(
    Path::new("ref.fa"),
    Path::new("sorted.bam"),
    Path::new("calls.vcf"),
    None, // target BED
    None, // primer mask BED
    "SAMPLE",
    &config,
)?;
println!("{} passing alleles", summary.pass_alleles);
# Ok::<(), anyhow::Error>(())
```

The API has no external process dependency. The CLI uses `samtools` only in example preprocessing and tests. Memory is proportional to the loaded reference, the capped pileup depth, and active-read BAQ cache. It does not accumulate every read or every site. At the configured depth limit it errors rather than downsampling.

## Statistical and output policy

For each usable molecule at a site, the caller separately retains base-call error `Pb`, mapping error `Pm` (`MAPQ=0` uses LoFreq's 0.5 special case), and alignment error `Pa`. Their merged null error is

`Pe = 1 - (1-Pb)(1-Pm)(1-Pa)`.

For each ALT, its observed molecule count is tested against the Poisson-binomial tail of **all** usable molecules' individual `Pe` values. This matches LoFreq's conservative specific-base test construction, which uses the full merged error per trial rather than silently dividing it by three. The usual case is an exact dynamic-programming tail. When depth times ALT count exceeds 20 million updates, the caller reports a conservative Chernoff upper bound and marks an undecidable result `STAT_UNRESOLVED`.

The fixed Bonferroni factor is three times the number of callable A/C/G/T reference bases after target and primer masking. `PERR` is the raw null-tail probability or stated upper bound; `PCORR` is its corrected value. The strand test is a two-sided Fisher exact test against reference molecule counts, with a separate configurable `--strand-alpha` (default 0.001). `LOW_DEPTH`, `LOW_ALT`, `ERROR_TEST`, `STRAND_BIAS`, and `STAT_UNRESOLVED` are distinct filters. Every observed ALT has a VCF record, including filtered candidates.

The VCF uses one biallelic record per observed ALT, including when several ALTs occur at the same position. This lets a strong allele remain `PASS` when a separate noise allele fails. `DP` counts all usable molecules; `AD` (`Number=R`) counts REF and the listed ALT; `OD` counts other observed alleles, so `sum(AD)+OD=DP`; `AF` (`Number=A`) is ALT/DP. `AS_FILTER` repeats the allele-specific decision. `QUAL` is `.` because a sequencing-error null p-value is not the VCF probability that the variant assertion is wrong. `FILTER=PASS` means filters were applied and passed; `FILTER=.` is never emitted. `REF` is checked against the FASTA and `POS` is one-based. Ambiguous reference positions are skipped.

SNVs have no left-alignment or padding ambiguity. Indel padding, contig-start representation, and normalization are **not implemented** because indel calling is deliberately absent. Mixed viral populations do not receive synthetic diploid genotypes or phase sets. Local haplotypes belong in a separate inference output.

## Compatibility and intentional differences

| Area | LoFreq 2.1.5 | minorcall 0.1.0 |
| --- | --- | --- |
| SNV evidence | Base, mapping, LoFreq BAQ; optional source quality | Base, mapping, htslib BAQ by default or LoFreq `lb`; no source quality |
| Error test | Poisson-binomial with early stopping/approximations | Exact tail under work budget, conservative bound beyond it |
| Multiplicity | Dynamic or supplied Bonferroni factor | Fixed three times callable reference bases |
| Strand filtering | LoFreq post-call filter and correction options | Per-ALT Fisher test at fixed threshold |
| Overlapping mates | Native pileup counts both in tested fixture | Same-QNAME/read-group overlapping mates count once; disagreement abstains |
| Missing base Q=255 | Installed LoFreq warned and capped it to Q93 in tested fixture | Observation excluded and counted |
| Output | Historically puts null-test Phred in QUAL; may use `FILTER=.` for raw calls | VCFv4.5, `QUAL=.`, null test in INFO, explicit PASS/failed filters |
| Indels | Optional when BI/BD and alignment qualities are available | Explicit abstention |

The default thresholds also differ: `minorcall` uses minimum MAPQ 20, base Q 10, depth 10, ALT molecules 2, and family-wise alpha 0.05. Differential runs set matching LoFreq thresholds and a fixed Bonferroni factor. See [validation evidence](docs/validation.md) and [source/licensing provenance](docs/provenance.md).

`viralhap` remains separate. The inspected `viralhap` 0.1.0 currently discovers its own candidates and does not expose an external VCF input; no behavior there was replaced. A generic downstream VCF consumer can use `minorcall` PASS SNVs. Adding VCF input to `viralhap` would require a separate validation step for any caller's VCF.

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

`benchmarks/run_sweep.py` requires the installed `lofreq`, `samtools`, and `bcftools`. `minorcall` itself requires none of these executables. For publication, MIT is proposed for the crate; see [LICENSE](LICENSE). No LoFreq C files or bundled third-party source were copied into this crate.
