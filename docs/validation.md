# Validation record for minorcall 0.1.0

## Reproduction

The installed comparator reported `lofreq 2.1.5` (build date 2024-12-10); `samtools` and `bcftools` reported 1.23.1. The paired sweep used the **same** coordinate-sorted indexed BAM for both callers. `tests/make_fixture.py` makes a known-composition mixture, `lofreq alnqual -b` adds `lb` alignment qualities, and `samtools index` indexes that prepared BAM. `minorcall` uses `--alignment-mode lofreq-lb`; LoFreq uses `-m 20 -q 10 -Q 10 -C 10 -a 0.05 -b 1290`. Both raw (`--no-default-filter`) and LoFreq default-filtered VCFs are retained. Per-case exact commands, exit status, stderr, preprocessing, versions, calls, and discrepancy reasons are in the `manifest.json` files below.

```sh
python3 benchmarks/run_sweep.py benchmarks/final_q40 \
  --depths 100 500 --frequencies 0.02 0.10 \
  --error-rates 0 0.005 --contexts ordinary homopolymer
python3 benchmarks/run_sweep.py benchmarks/final_q23 \
  --depths 100 500 --frequencies 0.02 0.10 \
  --error-rates 0.005 --contexts ordinary homopolymer --base-quality 23
python3 benchmarks/run_sweep.py benchmarks/final_high_depth \
  --depths 5000 --frequencies 0.01 --error-rates 0 --contexts ordinary
python3 benchmarks/validate_outputs.py benchmarks/final_q40
python3 benchmarks/validate_outputs.py benchmarks/final_q23
python3 benchmarks/validate_outputs.py benchmarks/final_high_depth
```

Each fixture contains one true SNV, with deterministic random sequencing substitutions. `Q40` states an error probability of 0.0001; injecting 0.005 substitutions deliberately miscalibrates those qualities. `Q23` implies about 0.005 error and approximates the injected error rate. The `homopolymer` context places the truth SNV within an A run; it does **not** test indel calling.

## Observations

Metrics count only `FILTER=PASS` records for both implementations; LoFreq's raw `FILTER=.` records are never treated as passing. Frequency error is absolute `AF` error **conditional on the truth allele passing**. Runtime excludes BAM generation and `lofreq alnqual`; it measures the caller process on the prepared BAM. Peak RSS is the child process maximum reported by macOS `getrusage`. The small cases are dominated by process startup.

| Sweep | Caller | TP / FP / FN | Mean conditional AF error | Median call time | Peak RSS range |
| --- | --- | ---: | ---: | ---: | ---: |
| 16 Q40 cases | minorcall | 12 / 20 / 4 | 0.00067 | 0.0200 s | 3.20–4.52 MiB |
| 16 Q40 cases | LoFreq | 12 / 20 / 4 | 0.00067 | 0.0468 s | 4.27–5.31 MiB |
| 8 Q23 cases | minorcall | 4 / 0 / 4 | 0.00100 | 0.0185 s | 3.22–4.52 MiB |
| 8 Q23 cases | LoFreq | 4 / 0 / 4 | 0.00100 | 0.0464 s | 4.19–4.97 MiB |
| 1 depth-5000 case | minorcall | 1 / 0 / 0 | 0 | 0.1219 s | 15.66 MiB |
| 1 depth-5000 case | LoFreq | 1 / 0 / 0 | 0 | 0.1323 s | 8.17 MiB |

Aggregating one truth allele per case gives the same precision and recall for both: Q40 precision 0.375 and recall 0.75; Q23 precision 1.0 and recall 0.5; depth-5000 precision and recall 1.0. These are descriptive counts from a single deterministic seed, not uncertainty estimates.

The 20 Q40 false positives occurred in the two depth-500 homopolymer fixtures with injected error 0.005. This is a **calibration failure under overconfident input qualities** for both callers, not evidence of calibrated false-positive control. There were no false positives in the eight Q23 cases, which are too few to establish calibration. The depth-5000 result shows that the Rust implementation does not have a universal RAM advantage. These deterministic synthetic fixtures are too small to establish a general speed or accuracy advantage. No independently characterized real mixture was available in the inspected repository, so real-data precision, recall, calibration, and indel behavior remain unmeasured.

All PASS site/allele sets matched LoFreq in these prepared fixtures. There were 32 shared Q40, four shared Q23, and one shared depth-5000 calls; shared support and AF matched. The null-tail Phred number derived from minorcall `PERR` differed by at most 0.95 from LoFreq's integer QUAL, consistent with rounding and numerical implementation. This compares the numerical null statistic only: minorcall leaves VCF `QUAL=.` under VCF assertion semantics. Every recorded presence discrepancy was a **filtered minorcall candidate** that LoFreq's raw caller omitted: 588 in Q40 and 608 in Q23. [The Q40 manifest](../benchmarks/final_q40/manifest.json), [Q23 manifest](../benchmarks/final_q23/manifest.json), and [high-depth manifest](../benchmarks/final_high_depth/manifest.json) list each allele and reason.

## Focused checks and VCF conformance

`cargo test --offline` checks the exact Poisson-binomial tail, conservative bound, and Fisher test. The Python end-to-end tests create and index real BAMs, then check CIGAR insertion, deletion, reference skip, soft clip, hard clip, padding, `=`, and `X` handling; reverse-strand counts; overlapping mates; duplicate and secondary exclusions; missing base and mapping qualities; strand imbalance; several ALTs at one position; primer masking; explicit depth-limit failure; and missing `lb` abstention. A separate negative validator test rejects a wrong REF, inconsistent depth, and wrong `Number=A` metadata.

The VCF target is the [canonical VCFv4.5 specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf), revision `e821e4f` dated 2026-02-25. For every one of the 25 sweep outputs, `bcftools view` parsed the plain VCF, BGZF VCF and BCF conversions round-tripped identical records, `bcftools norm -f ref.fa -c e` checked REF, and `tests/validate_minorcall_vcf.py` checked metadata, cardinalities, `AD+OD=DP`, AF, corrected p-values, filters, sample fields, order, and REF. All 25 passed; per-file evidence is in each sweep's `conformance.json`. The [EBI vcf-validator](https://github.com/EBIvariation/vcf-validator) source examined for an additional independent validator currently has grammars only through VCFv4.4, so it was not used to certify v4.5. [HTSJDK's developing 6.0 parser](https://github.com/samtools/htsjdk/blob/master/CHANGELOG.md) states VCFv4.5 support, but a local build was blocked because the Gradle distribution could not be fetched in this environment. An independent non-htslib v4.5 parser/validator remains a gap; the evidence therefore combines bcftools with a separate semantic validator rather than claiming full external certification.

There is no VCFv4.3 compatibility mode. Indels are not emitted, so VCF indel padding, contig-start representation, left normalization, and repetitive indel equivalence are not claimed or tested.
