# Dev-branch validation: threads and short indels

Checked 2026-10-27 with `minorcall 0.2.0-dev.1`, installed `lofreq 2.1.5` (2024-12-10 build; commit unknown), `samtools`/`bcftools 1.23.1`, and `rustc 1.95.0`. The canonical [VCFv4.5 PDF](https://samtools.github.io/hts-specs/VCFv4.5.pdf), revision `e821e4f` dated 2026-02-25, was checked again during this work. These earlier dev additions have since been merged into `main`: multithreaded experimental indels, CLI subcommands, empirical BI/BD calibration, terminal progress, native VCF.GZ/BCF/stdout output, and PASS-only default output. The original SNV baseline is documented in [validation.md](validation.md); [native alignment-quality work](native_alnqual_validation.md) is validated separately.

## Dev CLI and calibration behavior

`minorcall call` runs the caller (the legacy no-subcommand form still aliases it). `minorcall calibrate-indels` estimates and writes BI/BD tags to a calibrated, indexed BAM and an `OUTPUT.calibration.json` evidence file (override with `--audit`). The explicit calibration command requires an indexed reference FASTA (`.fai`) and indexed coordinate-sorted BAM. During `call --call-indels`, absent BI/BD tags are estimated internally using context-homopolymer empirical calibration v1 and temporary working files; the estimates appear in the call audit JSON. BI/BD tags already on the reads are replaced by the same calibration unless `--keep-indelqual` is given (`calibrate-indels` still preserves existing tags). `--require-indelqual` disables the automatic step and requires supplied BI/BD. Calibration is deliberately conservative, has not been validated against LoFreq Dindel, and does not generate alignment-quality `ai`/`ad` tags. Native alignment preparation can generate missing `ai`/`ad` independently; `--require-alnqual` disables that step.

File output defaults to PASS records and a sibling `OUTPUT.audit.json`. `--no-default-filter` includes filtered candidates. VCF, BGZF VCF, and BCF are selected by `.vcf`, `.vcf.gz`, and `.bcf` suffix or explicitly with `--output-format`. Omitting `--output` (or using `--output -`) writes the selected encoding to stdout and does not create an audit file unless `--audit PATH` is provided. Progress and summaries use stderr; interactive progress is enabled on terminal stderr and suppressed by `--quiet`.

```sh
minorcall call --reference ref.fa --bam sorted.bam --output calls.vcf.gz --call-indels
minorcall calibrate-indels --reference ref.fa --bam sorted.bam --output calibrated.bam
minorcall call --reference ref.fa --bam sorted.aq.bam --output - --output-format bcf --audit calls.audit.json --call-indels --require-indelqual
```

## Reproduce

```sh
cargo test --offline
python3 -m unittest discover -s tests -p 'test_*.py'
python3 benchmarks/dev_indel_differential.py benchmarks/dev_indel_validation
cargo clippy --offline --all-targets -- -D warnings
```

The [differential script](../benchmarks/dev_indel_differential.py) generates real indexed BAM from the [indel fixture](../tests/test_indels.py), removes its manually specified tags, runs `lofreq indelqual --uniform 40`, then `lofreq alnqual -b` to obtain BI/BD and `ai`/`ad`, and runs both callers on that same prepared BAM. Exact commands, versions, stderr, per-allele evidence, and normalized comparison are in [report.json](../benchmarks/dev_indel_validation/report.json). Uniform Q40 is a controlled test input, not calibration evidence. LoFreq's VCF lacked `##contig`; the script adds that declaration to a comparison copy so `bcftools norm` can write its normalized VCF. It does not change any allele or call field.

## Indel differential result

This differential harness explicitly supplies BI/BD and `ai`/`ad`, sets `--require-indelqual`, and requests `--no-default-filter`; its candidate counts describe that permissive diagnostic run, not the default CLI output or automatic calibration. After reference-aware `bcftools norm`, LoFreq raw output contains 5 indel alleles. Minorcall emits 6 candidate alleles: all 5 LoFreq alleles plus one filtered G insertion candidate (`ctg:61 C>CG`) at a multiallelic raw anchor. Minorcall marks 1 of its 6 candidates `PASS` (`ctg:104 AC>A`). LoFreq raw `--no-default-filter` records show `PASS`, so the two FILTER columns do not implement the same policy.

| Normalized allele | LoFreq raw QUAL | Minorcall decision | Main discrepancy |
| --- | ---: | --- | --- |
| `ctg:19 T>TC` | 31 | `ERROR_TEST` | Minorcall fixed family correction gives `PCORR≈0.212`; LoFreq's raw significance is not the same filter. |
| `ctg:20 C>CG` | 235 | `ERROR_TEST` | Minorcall tests the conservative any-insertion family at the shared raw anchor, incorporating the other insertion allele's low IDAQ. |
| `ctg:62 G>GC` | 120 | `ERROR_TEST` | Any-insertion test is conservative in this multiallelic context (`PCORR=1`). |
| `ctg:104 AC>A` | 513 | `PASS` | Both see 16 ALT reads; minorcall collapses an overlapping reference pair (`DP=39`, LoFreq `DP=40`). Its `PERR` is conservatively floored at `1e-30` for BCF Float interoperability. |
| `ctg:132 C>CA` | 31 | `ERROR_TEST` | Homopolymer allele left-normalizes from raw anchor 137; fixed correction gives `PCORR≈0.205`. |

Minorcall's extra filtered allele has 4 supporting reads at raw anchor 62. LoFreq did not emit it under the command above; the available output does not establish its exact internal rejection reason. `QUAL` is intentionally `.` in minorcall, because its null-tail p-value is not a posterior assertion error. LoFreq QUAL and minorcall `PERR`/`PCORR` have different meanings and should not be ranked as interchangeable qualities.

The integration suite also checks CIGAR insertions/deletions, two insertion alleles at one anchor, a repeat, overlapping mates, missing BI/BD, target edges, reads ending at an indel anchor, one versus four worker equality, malformed semantic VCF rejection, and REF concordance. The 6 candidate records passed the local semantic validator, `bcftools view`, `bcftools norm -f`, and plain VCF to BGZF VCF/BCF round trips. The Rust normalizer has unit cases for tandem repeats and the contig-start insertion/deletion padding rule. A leading terminal CIGAR indel without a pileup anchor is still an explicit abstention; no end-to-end contig-start indel call is claimed.

## Thread behavior

The [thread measurements](../benchmarks/dev_thread_validation/measurements.json) used the existing synthetic depth-5000, 200-base SNV BAM with LoFreq `lb` tags, 37-base chunks, release build, and three runs per setting. One and four workers produced byte-identical VCFs; the integration tests also assert identical audit summaries for SNVs and indels.

| Workers | Median elapsed | Median peak RSS |
| ---: | ---: | ---: |
| 1 | 0.125 s | 15.94 MiB |
| 4 | 0.072 s | 39.02 MiB |

The first one-worker run was a cold-cache outlier (0.526 s). These small local runs show a memory cost and a possible speed benefit for this one high-depth fixture. They do not establish scaling on larger genomes or a general speed improvement. The default remains one worker.

## Remaining validation and method limits

Indel calls use BI/BD and event-read `ai`/`ad` tags; no base quality is substituted. Automatic calibration fills missing BI/BD, and native alignment preparation separately fills missing `ai`/`ad` for supported events. Missing, overlength, or discordant-mate evidence excludes the molecule from `DP`/`AD`/`AF` but is retained per anchor as an unscored molecule. For each candidate allele, unscored molecules that could support it (they show its event, or an unclassifiable one) or contradict it (they show another allele or reference through its right flank) are counted as `UNSCORED`. The allele's filters are re-evaluated with contradicting molecules added as certain errors, and again with supporting molecules added as error-free; `INDEL_QUALITY_INCOMPLETE` is added only if either result differs in pass/fail from the scored-only result. Strand bias uses scored molecules in all three evaluations. A mate that ends at the anchor but disagrees with a mate showing the event is still treated as discordant and unscored, which is conservative: it cannot refute the event but is not yet resolved as support. The method tests an upper bound for any event of the same type at the raw anchor. This preserves a defensible family-wise correction after choosing among observed alleles, but can reject a high-quality allele when another allele has low alignment quality. The caller does not perform local assembly or realignment, does not merge denominators from distinct raw placements of one normalized allele, and filters such placement ambiguity. It skips events longer than `--max-indel-len` and errors when a required left-shift search exceeds `--max-indel-shift`.

No independently characterized real mixture, technology-specific BI/BD calibration series, or broad indel precision/recall benchmark was available here. The synthetic fixture proves execution and exposes differences; it does not validate indel sensitivity, specificity, or calibration. The [supplied real-sample agreement check](real_sample_comparison.md) uses the same prepared BAM for both callers, but has no independent truth labels and does not validate the new BI/BD calibration because that BAM already contained BI/BD. The independent non-htslib VCFv4.5 validator gap described in [validation.md](validation.md) also remains. The caller stays separate from viralhap pending downstream validation.

## Indels beyond the ai/ad limit

LoFreq computes `ai`/`ad` only for CIGAR events up to 16 bp. Minorcall scores events up to `--max-aligned-event` (default the smaller of 50 and `--max-indel-len`; `--max-aligned-event 16` reproduces LoFreq) and handles anything longer in layers:

1. **Generator.** A read with an event beyond the limit keeps `ai`/`ad` for its short events; the long event's anchor holds Q0 (not computed). Previously the whole tag was withheld, so a read with both an 8 bp and a 20 bp deletion supported neither. On a synthetic BAM of such reads the original binary found no usable `ai`/`ad` and aborted.
2. **Caller.** `--long-indels label` scores an event beyond the limit from BI/BD and MAPQ with at least 20 aligned bases on each side and marks the allele `NO_ALIGNMENT_QUALITY` so it cannot PASS; `pass` removes that mark; `off` leaves the molecules unscored. Because this error test omits alignment uncertainty it is optimistic, hence the label. Unscored events seen in two or more molecules are listed in the audit.
3. **Why 50 bp is the default.** `benchmarks/long_event_alnqual_check.py` simulates reads with known deletions and scores them:

| Case (base Q30, 1% error, 200 reads per cell) | Result at the anchor |
|---|---|
| True deletion, 8 / 16 / 17 / 30 / 50 bp | median Q 28-30; 66-80% reach Q20; ~0% Q0 |
| Same read, gap placed 2 or 5 bases away | Q0 for 92-100% at every length |
| Whole repeat units deleted, left-aligned | median Q 45-47; 97-99% reach Q20 |
| Same, not left-aligned | low (also at 6 bp: the model assumes left-aligned CIGARs) |

At base Q40 with 2% error the true-deletion rows are median Q33-38 with 62-69% at Q20. On the `nCoV_714_psg_27` sample, scoring up to 50 bp gave real qualities to the three alleles that `label` mode flagged for review (21650 21 bp, 21667 18 bp, 21748 37 bp), which then PASS; the two 3-read alleles still fail `ERROR_TEST`, and all short-indel records are unchanged. There is no LoFreq output beyond 16 bp to compare against, so this validation is by simulation only.

## Indel error floor

Automatic BI/BD calibration takes an upper bound of the error rate per homopolymer-length bin. It used to clip the result at Q30, which bound in every bin: the unclipped estimates on `nCoV_714_psg_27` run from Q57 for 1 bp homopolymers to Q24-26 at 6-8 bp. The cap is now Q60 (`--indel-calibration-max-phred`). With BI/BD stripped from that sample, the PASS indel count was 13 at Q30 and 28 at Q40, Q50 and Q60, all also passed with LoFreq's dindel BI/BD, so above Q40 the data, not the cap, decide. With no data the estimate still falls back to at most Q20.

## SNV error calibration

Evidence for the sample-calibrated substitution error rates, from simulated SARS-CoV-2 reads with exact truth at 1,000x (harness not in the repository; default settings):

| Scenario | Caller | Recall | Precision | False PASS calls, variant-free sets |
|---|---|---|---|---|
| Honest qualities | LoFreq | 0.70 | 1.00 | 0 / 3 sets |
| Honest qualities | minorcall before calibration | 0.38 | 1.00 | 0 / 3 sets |
| Honest qualities | minorcall now | 0.70 | 1.00 | 0 / 3 sets |
| Base qualities inflated by Q10 | LoFreq | 0.70 | 0.94 | 6 in 3 of 6 sets |
| Base qualities inflated by Q10 | minorcall before | 0.38 | 0.67 | 14 in 6 of 6 sets |
| Base qualities inflated by Q10 | minorcall now | 0.70 | 1.00 | 0 in 0 of 6 sets |

The recall gain is the indel error floor and the 50 bp default; the precision gain under inflated qualities is the SNV calibration, which loses no true positive. At 3,000x (128 variants, 4 variant-free sets, honest qualities) minorcall reaches recall 0.84 and precision 0.98 against LoFreq's 0.82 and 0.98, with SNV recall 0.79 against 0.63. The two spike-in false positives are shared with LoFreq and sit beside 10-20% indels, an alignment artefact. Variants still missed have 1-4 alternate reads; Benjamini-Hochberg control recovered one more of 64 and was not adopted.

On the real `nCoV_714_psg_27` sample calibration raises passing SNVs from 21 to 30. Seven of the 9 new calls are enriched above background in passages 21, 24, 30 and 33 (95th-percentile background 0.34%); two are not. This is concordance, not truth.

## SNV context model (default; `--disable-context-model` restores the calibrated model)

Held-out null calibration on real reads: each passage BAM is split by read name into halves A and B; sites with an ALT at >= 0.5% (>= 3 reads) in half A are removed, and the PERR distribution of all candidate ALTs in half B is compared with the number of site x ALT tests (expected fraction at most 1; "x" below is observed / expected). Pooled counts at PERR <= 1e-4 / 1e-5 (x):

| Passage (half B) | nominal | calibrated | context |
|---|---|---|---|
| psg_27 | 0.9 / 5.7 | 2.3 / 12.5 | 0.6 / 3.4 |
| psg_12 | 1.5 / 4.5 | 5.3 / 23.7 | 1.5 / 6.8 |
| psg_33 | 1.9 / 9.0 | 3.5 / 13.5 | 0.6 / 1.1 |
| psg_0 | 5.7 / 26.9 | 20.7 / 113 | 5.8 / 34.8 |

Both parts matter (psg_27, 2% removal, <= 1e-5): calibrated 35.8x, context factors only 22x, dispersion only 6.7x, both 10x. On variant-free ART reads the model reduces to the calibrated one (no factor passes the held-out test, `phi` about 0.01). psg_0 stays anti-conservative: its excess noise (G>T, G>C, one-base G deletions) is not captured by trimer context.

Simulated SNV-only sets (128 SNVs, 1,000x, 10 datasets; errors added to ART reads without touching truth; `main` is c9e7724). Recall / false-positive PASS calls per dataset:

| Scenario | main | context | context factors only | dispersion only |
|---|---|---|---|---|
| honest ART | 87 / 0.0 | 87 / 0.0 | 87 / 0.0 | 87 / 0.0 |
| qualities +10 | 84 / 0.0 | 84 / 0.0 | 84 / 0.0 | 84 / 0.0 |
| trimer motifs (6) | 84 / 39.3 | 85 / 0.0 | 86 / 0.1 | 72 / 0.9 |
| gamma per-site rates (shape 0.3) | 81 / 48.8 | 70 / 3.3 | 81 / 48.6 | 70 / 3.3 |
| motifs + cycle tail + gamma | 78 / 135.8 | 64 / 12.1 | 78 / 108.6 | 64 / 6.8 |
| 60 random hotspots, 0.3-1.5% | 87 / 33.4 | 84 / 31.2 | 87 / 33.5 | 84 / 31.2 |

Context factors remove motif noise at no recall cost; dispersion removes site-level noise but loses 0.5-2% variants (about 3-14 of 128 SNVs), which are indistinguishable from that noise. Random hotspots are not learnable and stay. Real passages: PASS SNVs fall from 185/51/88/83/54/60/64/52/62/51/30/144/41 to 41/25/32/44/26/29/27/28/32/23/20/28/21 (psg_0..33). The calls lost in psg_0 persist (>= 2 of 4 siblings at >= 0.5%) 3% of the time, in psg_33 5%, in psg_15 42%, psg_12 44% (matched background 20-33%); calls only the context model passes are rare (0-3) and persist. Training adds about 1 s at 4 threads on a 30 kb genome (two extra passes). It is the default because it removes noise without losing recall on honest or inflated qualities, at the cost of 0.5-2% of true variants in very noisy simulations.

Independent check on public data: 40 MiSeq runs of synthetic influenza mixtures (`PRJNA865369`; wild-type and variant RNA at 0.4-50% variant frequency and 10^3-10^7 copies; 43 truth SNVs per run in PB2, HA and NA, 5,391 bp). With the current defaults (build `03d93fb`, after the contig-overhang fix, `LPERR` and the indel dispersion model) minorcall has recall 0.998 and 378 false positives (143 SNV, 235 indel; 9.5 per run); LoFreq 2.1.5 has recall 0.946 and 3,675 (1,442 SNV, 2,233 indel); iVar at its default (allele fraction of 3% or more) has recall 0.753 and none, because it reports nothing below its threshold; that zero is the threshold, not a cleaner caller (at a common 3% floor on the CleanPlex data below, iVar makes as many errors as minorcall and LoFreq). For comparison, the build before the indel dispersion model made 1,673 indel false positives, 98% of them 1 bp and 63% in homopolymers of 4 or more. One replicate per cell; amplification errors cannot be separated from sequencing errors, and the truth design lists SNVs only, so false positives (indels especially) are upper bounds.

**`LPERR` as a ranking score.** `PERR` is floored at 1e-30, so on the influenza runs above 1,942 of the candidates tie at the top score (precision 0.855) and sweeping `PERR` reaches best F1 0.907 against 0.964 for ranking the same candidates by allele fraction. `LPERR` is the unfloored `-log10` of the same tail, computed from the linear Poisson-binomial tail while it is above 1e-250 and by an exponentially tilted exact recomputation below that (checked against closed binomial tails from 1e-5 to below 1e-1000 to relative 1e-9; the 1,000x and 3,000x benchmark BAMs reach `LPERR` 527 and 1,568). It leaves `PERR`, `PCORR`, and every filter unchanged (20,930 records of the 1,000x BAM identical apart from the new field) and does not change calling time measurably (2.34 s against 2.27 s, 4 threads, minimum of 5). On 9 of the 40 influenza runs (copy numbers 3, 5, 7 at expected frequencies 0.5, 0.0313, 0.0039; every candidate swept, 387 truth instances, default PASS point recall 0.977, precision 0.503):

| Ranking | best F1 | recall at precision >= 0.90 |
|---|---|---|
| `PERR` | 0.854 | not reached |
| `LPERR` | 0.877 | 0.824 |
| `LPERR`, AF >= 0.005 | 0.944 | 0.979 |
| `PERR`, AF >= 0.005 | 0.944 | 0.979 |
| AF | 0.955 | 0.995 |

`LPERR` separates the 364 candidates tied at the `PERR` floor (316 true) and lifts the best F1 from 0.854 to 0.877, but the dominant false positives are significant, low-fraction recurrent artefacts, so an allele-fraction floor does more than any significance score; once one is applied the floor in `PERR` no longer matters on these data. Where the context model's dispersion applies, `LPERR` multiplies the exact tail by the negative-binomial to Poisson ratio even below the floor, where `PERR` uses the (more conservative) negative-binomial tail alone.

Indel calibration by base. On `nCoV_714_psg_0` with BI/BD stripped (3.4k depth), the length-only calibration passes 185 SNVs and 315 indels; 213 of the 228 one-base deletions delete a G. With `--snv-model context` (which also bins BI/BD by the deleted base and cross-fits) the totals are 44 SNVs and 175 indels, G deletions fall from 213 to 67, and `persistence_check.py` finds 64% of SNVs and 40% of indels persisting in the other passages (excess over chance 0.62 and 0.37) against 51% and 22% (0.48 and 0.19) before. Flanking-base context for indels, and the other passages, are not yet checked.

## Indel site-to-site variation (default; `--disable-context-model` removes it)

Diagnosis (event-type p-value, PERR, per anchor and type, at non-variant anchors; 8 influenza runs, observed/expected counts of anchors below a level; indels are not in the truth design and are counted as false positives, an upper bound because stock, in-vitro transcription or RT-PCR indels cannot be excluded). Before the change, deletions in runs of 4 bases were 7x over at p<0.01 and 350x over at p<1e-4, runs of 5+ 14x and 800-1,300x, insertions similar from run length 3, and the excess grew monotonically with run length. By deleted/following base A was worst (deletions 21x over at p<1e-3, insertions 14x), C and G insertions least (2-4x). In SARS-CoV-2 psg_0 even 1-2 base runs were 13-15x over at p<1e-3 (one-base G deletions); psg_27 was nearly calibrated except runs of 3+. The pooled (base, run length) rate is correct on average; the failure is a heavy tail of hotspot anchors.

Change: `phi` per type and run-length class, fitted in the BI/BD calibration pass from cross-fitted expectations and applied through the SNV model's negative-binomial widening (`error_model::widen_scored_tail`, which also widens `LPERR`). Unbounded, the fit reaches the search limit (about 16) and removed a fifth of true 1-2% indels in the errsim suite; capping at 1 is the compromise (cap 0.5: 110/126 recall, 15 FP; 1: 108/126, 11 FP; 2: 103/126, 6 FP; off: 111/126, 21 FP on errsim, 1 bp-plus indels, PASS, 14 datasets).

Results (default settings, PASS indels; SNV calls identical in every run):

| data | before | after |
|---|---|---|
| influenza, 8 runs, indel FP | 374 (G one-base deletions 43) | 41 (5) |
| SARS-CoV-2 psg_0 | 175 (G one-base deletions 67) | 24 (0) |
| SARS-CoV-2 psg_12 | 22 | 7 |
| SARS-CoV-2 psg_27 | 32 | 13 |
| errsim suite (14 datasets), true indels found / FP indels | 111/126 / 21 | 108/126 / 11 |

The claim for this change rests on the influenza mixtures (the truth design lists SNVs only, so indel calls are counted as false positives and the figure is an upper bound on caller error: 374 -> 41; the calls are 98% 1 bp and mostly in homopolymers, which fits artefact but does not prove it, and no wild-type-only control is available) and on the injected-error oracle simulation, where it costs about 3% of true indels (111 -> 108 of 126). The passage series is not evidence for or against it. Persistence across passages was measured (psg_0: 50 of 175 indel calls recur in sibling passages before, 13 of 24 after; psg_27: 21 of 32 before, 9 of 13 after), but recurrence is only weak concordance: recurrent indels may be reproducible artefacts of the sequencing, alignment or LoFreq-derived indel-quality pipeline rather than biology. The 37 persistent psg_0 calls the change removes may be such artefacts, and that cannot be resolved with these data.

Calling time on a 5.4 kb influenza run (4 threads) is unchanged (21.4 s before and after). Remaining miscalibration: runs of 4+ at p<1e-4 are still 5-90x over, and the cap trades power for calibration, so real low-frequency indels in homopolymers at shallow depth are the cost. Commands: `benchmarks/harness/persistence_check.py` for persistence; the errsim suite for recall.

### Indel widening on HCMV strain mixtures

Independent check on real data with known differences: Deng et al. 2021 (`PRJEB32127`), HCMV mixtures of two strain pairs (AD169 with TB40/E, Merlin with TB40/E) at 1:10 and 1:50 plus pure-strain controls, MiSeq 2x300, truth from the authors' MUMmer variant files (3,486 variants, 185 indels, for the AD169 pair; 4,028 and 244 for the Merlin pair). Reads were aligned with BWA-MEM (-k 31) and duplicates removed, as in the paper; six of the ten runs were used (1:10, 1:50 and the pure dominant strain, per pair).

- Pure controls (every call at less than 50% allele fraction is an error; calls at 50% or more are fixed differences between the sample and the assembly): minorcall 67 errors (26 SNV, 41 indel), LoFreq 741 (261, 480).
- SNV recall in the mixtures matches LoFreq run with the authors' parameters (0.79-0.86 against 0.81-0.86) with fewer false positives.
- 605 of the 858 truth indels in the four mixtures are never a candidate in any caller. Of the 253 that are, the widening above passed 136; with it off, 232 (LoFreq 220). The loss was in homopolymers of 6 or more and at 3% or more. The fitted dispersion sat at its cap of 1 in every sample, including the controls, so the cap, not the data, set the tail. A site then needs roughly 17 times its class's mean error rate to pass. Sweeping the cap moves along one curve and no value is better on every measure (reachable true indels at 10% or more / control indel errors / simulated true indels / influenza indel calls, cap 0.25: 48 of 50 / 144 / 111 of 126 / 124; 1: 29 / 41 / 108 / 47; 4: 9 / 13 / 100 / 19).
- Widening therefore no longer applies to alleles at 10% or more of the reads (`INDEL_WIDENING_MAX_AF`). At 10% or more: 29 of 50 reachable true indels became 50 of 50 (AD169 1:50 with Merlin 1:10); on runs not used to choose it, 50 of 65 became 65 of 65 (AD169 1:10) and 0 of 3 became 3 of 3 (Merlin 1:50). Cost: 14 more control indel errors, 13 of them in the Merlin control at 10-50% allele fraction, probably stutter in long homopolymers; a single sample cannot tell that from a real indel. Simulated indels (108 of 126, 11 false positives) and influenza indel calls (47) are unchanged. Below 10% the trade is unchanged: lowering the cap there gained true indels at a worse rate than it added errors.
- `INDEL_QUALITY_INCOMPLETE` was kept: ignoring it recovers about 45 true indels but adds about 89 control errors.
- This is one DNA virus whose truth indels are strain differences, a different population from within-host minor variants; the 10% rule rests on the two pairs above.

### Linkage rescue for indels below 10%

The cap sweep above is one trade-off curve, so below 10% a different kind of evidence is needed. A real indel in a mixture sits on reads that also carry that haplotype's variants; an error indel does not. For an indel that fails only the error test or `INDEL_QUALITY_INCOMPLETE` (at least 10 alternate reads and 1% of the reads, under 10%), the caller reads the molecules within 250 bp, takes as partners the positions where a non-reference base has at least 10 reads, at least 1% of the reads, and a fraction within a factor of two of the indel's, splits the molecules by whether they carry the indel and the partner base, and runs a one-sided Fisher exact test. The best partner, corrected for the partners examined and for the genome-wide number of indel tests (the same correction as the error test), rescues the allele. Absent or weak linkage changes nothing, so data without haplotype structure (the influenza and SARS-CoV-2 libraries, the simulations) give identical output. Partners come from the reads, not from the SNV calls, so the result does not depend on how the genome is cut into chunks (checked with `--chunk-size` 777 and 50000).

HCMV mixtures, true indels passing (the paper's truth) and all passing indels, before and after: AD169 1:50 39 to 60 of 185 (all 82 to 136; LoFreq 59 and 231); Merlin 1:50 19 to 42 (91 to 152; LoFreq 41 and 353); Merlin 1:10 50 to 51 (154 to 187; LoFreq 52 and 388); AD169 1:10 67 to 67 (143 to 148; LoFreq 68 and 227). Whether the rescued calls that are not in the truth (33, 38, 32 and 5) are real is not known: they are linked to strain variants, which a real indel is, but a haplotype can also change the local error rate or the alignment, so the HCMV truth cannot settle it. In the pure controls the rescue added 2 calls in the AD169 control (adjacent 2-bp deletions linked to one SNV, a probable minority subpopulation), so control indel errors went from 55 to 57. Simulated indels (108 of 126, 11 false positives), 8 influenza runs (47 indel calls), SARS-CoV-2 passages 0 and 27 and two further influenza runs were identical to before. Calling time on a 1:50 HCMV run went from 51 to about 54 s. The 1% floors on the indel and its partner were added after a deeper dataset exposed a flaw: in a Twist ARTIC v3 dilution series (`PRJNA737419`, about 45,000x), the 1:64 mixture of a B.1.1.7 control into a Wuhan-like control passed 146 extra indels at 0.04-0.11% whose partners were other noise alleles on the same reads, none a B.1.1.7 variant (errors cluster on damaged reads, and 0.05% is 30 reads at that depth). With the floors the rescue passes none there. On HCMV the true indels passing are unchanged in all four runs; the floors only removed unverified passes (10 in Merlin 1:50, 1 in Merlin 1:10) and the 2 calls the rescue had added to the other pure control. Prototype and checks in the benchmark folder (`hcmv/linkage.py`, `hcmv/hapscore.py`).

Haplotype-level scoring (any subset of a caller's calls that, applied to the reference, gives the true haplotype of a truth cluster, so equivalent representations count) changed at most 3 of 123 clusters, so exact-allele scoring was not hiding recovered indels. The truth SNVs that minorcall misses in the 1:50 mixtures have a median read fraction of 0.1% against about 2% expected, so they are not recoverable from these reads and an SNV linkage rescue would not help.

### SARS-CoV-2 ARTIC v3 dilution series with known truth

Public data: `PRJNA737419`, a B.1.1.7 Twist synthetic control (Twist 15) diluted into a Wuhan-like Twist control (Twist 3) at 1:1 to 1:64, plus the undiluted Twist 15, amplified with ARTIC v3 primers and sequenced on an Illumina instrument at 40,000-70,000x. Seven runs were used: two pure Twist 15 replicates (a clonal control) and mixtures at 1:64, 1:64 (second replicate), 1:32, 1:16 and 1:4. The deposited read 2 is stored in read 1's orientation (no pair was properly paired until it was reverse-complemented), so reads were aligned with read 2 reverse-complemented, and ARTIC v3 primers were clipped with `samtools ampliconclip`. Truth: 29 SNVs fixed (at least 90%) in both pure replicates, found with minorcall itself and outside the 9 bp deletion region where one deletion is written several ways, and the three B.1.1.7 deletions (9, 6 and 3 bp, judged by event). Only high-frequency consensus variants define truth, and the nominal minor fractions (1.5% to 20%) were measured lower: median true-SNV fraction 1.2-2.3% (1:64, 1:32), 3.6% (1:16), 13.7% (1:4).

| | True SNVs of 29 | Deletions of 3 | SNV errors | Indel errors |
|---|---|---|---|---|
| minorcall, mixtures (5 runs) | 21-26 | 3 in every run | 235-344 | 148-233 |
| LoFreq 2.1.5, mixtures | 18-23 | 3 in every run | 357-628 | 2,254-3,352 |
| minorcall, pure controls (2) | - | - | 137, 240 | 314, 217 |
| LoFreq, pure controls | - | - | 277, 321 | 2,486, 2,868 |

Errors are PASS calls below 50% that are not truth. At this depth most are below 0.5% (minorcall's pure controls: 414 and 418 of 451 and 457 errors, 8 and 11 at 3% or more), so ultra-low calls need the allele-fraction floors above for any caller; the two reproducible 3% or higher errors are the poly-T indel pair at position 11074 (stutter). The true SNVs minorcall misses are amplicon dropout (position 241: depth 7,000 against 130,000 elsewhere; 24914: depth 128) or sit inside the deletion region. Linkage rescue made no difference here once the 1% floors were in place, and without them it passed 146 noise-level indels in the 1:64 mixture (see above). The pure control at about 70,000x calls in 5 minutes.

### CleanPlex amplicon mixtures with known truth

Public data: Kubik et al. 2021 (*Clin Microbiol Infect* 27:1036; `PRJNA681574`, study `SRP295148`), synthetic Twist SARS-CoV-2 RNA controls spiked into human reference RNA, CleanPlex SARS-CoV-2 panel (Paragon #918011), MiSeq 2x150. Ten of the 139 runs were used: the `SG_Intrahost5` series at 1,000 copies, Twist Controls 1 and 4 each at a nominal 1%, 2.5%, 5% and 10% in Control 2 (the reference), two replicates per level, plus the two pure Control 2 replicates; mean depth about 4,000x. Truth is derived from the controls' own genomes (MT007544.1 and MT106054.1 aligned to NC_045512.2): 7 Control 4 SNVs, 3 Control 1 SNVs and the Control 1 10 bp deletion, 11 variants. Control 2 equals the reference, so every other call is an error, at any allele fraction.

The panel's primer coordinates are not published by the vendor; the 343-pair table of the original panel came from a public third-party repository (`nf-cleanplex-preprocess`) and was checked against the data: 99.5% of forward reads start exactly at a primer start and 99.2% of reverse reads end exactly at a primer end. Primers were clipped with `samtools ampliconclip`. The measured fractions of the truth variants are well below nominal, as in the ARTIC series: median 0.27%, 1.5%, 3.9% and 10.2% at nominal 1%, 2.5%, 5% and 10%. The 1% level is therefore close to the noise floor and says little. Settings were each tool's default as in the harness (iVar AF of 3% or more, FreeBayes AF of 1% or more and 2 alternate reads, both harness choices); allele-fraction floors were applied after the fact to every caller's default calls. **Only compare callers at the same floor.** iVar and FreeBayes cannot report below their built-in cutoffs, so their low error counts in the "none" and "1%" rows are their thresholds at work, while minorcall and LoFreq are reporting everything above their statistical tests. The rows at 3% and above are like for like.

True variants found, of 11 (mean of the two replicates; replicates differ by at most one):

| Nominal level | minorcall | LoFreq 2.1.5 | FreeBayes | iVar |
|---|---|---|---|---|
| 10% | 11 | 8 | 11 | 10 |
| 5% | 10 | 8 | 11 | 6-7 |
| 2.5% | 7 | 7-8 | 8 | 2 |
| 1% | 2-3 | 3 | 1-3 | 0 |

LoFreq misses the same three variants at 10% in both replicates (two SNVs, 18603 and 19175, at 1,400-3,100x, and the deletion at 29749); the reason was not examined. iVar misses the deletion.

Errors per run, over all ten runs, with an allele-fraction floor applied to every caller:

| Floor | minorcall | LoFreq | FreeBayes | iVar |
|---|---|---|---|---|
| none | 698 | 2,156 | 376 | 17 |
| 1% | 169 | 222 | 376 | 17 |
| 2% | 35 | 33 | 59 | 17 |
| 3% | 15 | 13 | 24 | 17 |
| 5% | 7 | 5 | 11 | 9 |

iVar's 17 errors per run with no floor is not evidence of a cleaner caller: at a common 3% floor it makes 17 errors per run against 15 (minorcall), 13 (LoFreq) and 24 (FreeBayes), and in the two pure Control 2 runs 25 of minorcall's 26 errors at 3% or more are also iVar errors (recurrent amplification and stutter sites such as 4539 and 11074). What iVar's 3% cutoff costs is sensitivity: at that floor it finds 10 of 11 variants at nominal 10% and 6.5 at 5% (minorcall 11 and 6.5, LoFreq 8 and 6, FreeBayes 11 and 7), and without a floor 2 at 2.5% against 7-8 for the others.

In the pure Control 2 runs minorcall made 701 and 691 PASS calls (LoFreq 2,071 and 2,005; FreeBayes 346 and 435; iVar 16 and 18), mostly SNVs and indels at 0.5-3% allele fraction. SNV and indel errors are about equally frequent at floors up to 2% (minorcall at 1%: 88 SNV and 81 indel per run; at 2%: 15 and 20) and indels run higher above that (3%: 6 and 9; 5%: 2 and 5, a few calls per run). The truth set holds one indel, so this data cannot say what an indel-specific floor would cost in sensitivity. Only 17-35 of minorcall's roughly 700 errors are shared by the two replicates of a level (LoFreq 159-277 of about 2,000-2,700), so most are not recurrent hotspots but sporadic amplification errors, which a per-sample error model has little to learn. The false-positive reduction against LoFreq seen on the influenza mixtures and the injected-error simulator therefore does not carry over here: it is about two thirds fewer errors at no floor, about a quarter fewer at a 1% floor, and none at 2% or more. minorcall finds more true variants than LoFreq and iVar at 5-10% and up to one fewer than FreeBayes at 2.5-5%, with fewer errors than FreeBayes at every floor (169 against 376 at 1%, 35 against 59 at 2%, 7 against 11 at 5%).

The opt-in artefact filters (`--artifact-filters`, with `--amplicons` built from the primer table) were also tried on the same runs. `read-position` removed 51 of about 7,000 errors and no true variant; `amplicon` removed 29 errors and 7 true variants (19065 and 18975, where one of two overlapping amplicons shows no alternate reads, probably a consequence of the gaps in the synthetic genomes, which was not checked); `independence` removed about 13 more calls than the other two together. Errors per run fell from 698 to 690-696, so the remaining errors are not read-position or amplicon artefacts, and none of the filters is recommended for this library type. Only the allele-fraction floor helped.

Limits: 11 truth variants and two replicates per level, so differences of one or two calls are not significant; the fractions are nominal mixtures of synthetic RNA, with gaps in the genome every few kilobases; the primer table is third-party; the paper's own mispriming removal was not applied to any caller; iVar and FreeBayes were run at the harness thresholds described above, not tuned. Sub-1% allele fractions are not resolved by any caller on this data.

### Replicate concordance (`minorcall replicates`)

Applied to the CleanPlex mixtures above, two replicates per level, defaults (an allele must PASS in both), inputs called with `--no-default-filter` and no allele-fraction floor. True variants kept (of 11) and errors, with one replicate alone in parentheses:

| Nominal level | True variants kept | Errors kept |
|---|---|---|
| none (pure reference) | 0 | 17 (701) |
| 1% | 1 (2) | 24 (777) |
| 2.5% | 5 (7) | 27 (630) |
| 5% | 9 (10) | 35 (801) |
| 10% | 11 (11) | 23 (718) |

Sporadic amplification errors differ between replicates and almost all disappear; real variants at 5% and above mostly stay, while a variant measured near 1% is often seen in one replicate only and is lost. The errors that remain are shared and systematic (stutter at long homopolymers such as 11074, primer-site artefacts), which concordance cannot remove. Whether allele-fraction agreement could separate true variants from shared errors was tested and does not help: for alleles that PASS in both replicates the median ratio of the two fractions is 1.39 for true variants and 1.35 for errors, and a two-proportion test on the read counts (p < 0.001) would reject 7 of 26 true variants and 14 of 126 errors, because at 1,000 template copies the sampling of templates dominates the sampling of reads. `REPHET` is therefore reported and never filters. This evidence is two replicates per level on one library type: how it carries to three or more replicates, other chemistries, or lower template input is untested, and biological replicates must not be filtered this way.

### Local haplotypes (`minorcall haplotype`)

Two checks on real data with known structure. (1) Twist 10% mixture (CleanPlex, 4,000x): the Control 4 SNV at 18975 and the Control 1 SNV at 19065 lie on different genomes, 90 bp apart. Of 2,326 molecules informative at both, 80% show neither, 9.4% only 19065, 6.7% only 18975, and none shows both (patterns `00001`, `10000`, no `10001`): the pair is in trans, as it must be. Several nearby low-fraction alleles in the same block are errors or artefacts and appear as rarer patterns; a deletion at 19011 is seen on 27 of the 246 molecules that carry 19065 (11%) but on 19 of the other 2,080 (0.9%), so a low-fraction allele can be strongly enriched on a real variant's haplotype without being a variant itself. (2) HCMV AD169 with TB40/E at 1:10 (3,090 PASS alleles, MiSeq 2x300): 487 of the 530 blocks with at least three alleles and at least two haplotypes contain the all-alternate haplotype, as expected when the minor strain's differences travel together. Blocks bounded by 12 molecules have wide intervals (a 68-allele block with 7 and 5 molecules is reported but should not be quantified). No haplotype frequencies were validated against known mixture proportions beyond these two cases; the CleanPlex data cannot test cis linkage, because no two same-genome variants lie within one amplicon.

### Amino-acid annotation (`minorcall annotate`)

Checked against `bcftools csq`, with each record run through `csq` on its own: `csq` places every record of a VCF on one haplotype, so it merges nearby alleles and shifts positions after an upstream frameshift, which is not the question an allele-alone annotation answers. `csq` rejects the NCBI GFF3 ("No usable transcripts"), so it was given the gene/mRNA/CDS GFF3 that `--write-csq-gff` writes from the same input, with a haploid genotype added to each record.

- **SARS-CoV-2** (PASS alleles of a 10% CleanPlex mixture, 729 records; the NCBI NC_045512.2 GFF3 read directly gives 12 transcripts including ORF1ab with its ribosomal frameshift and mature-peptide names such as `nsp1:L27I`; 715 records, 1,013 entries): the consequence agrees in 1,011 of 1,011 entries `csq` also reports, and the residue and position in 545 of 545 substitutions. Frameshifts, in-frame events, stop gains and synonymous changes are all included.
- **Strand, splicing and phase** are not exercised by SARS-CoV-2, whose genes are all on the plus strand and unspliced. A synthetic annotation on the same sequence was used: a spliced plus-strand gene whose second exon starts mid-codon, a minus-strand gene, and a spliced minus-strand gene with a non-zero phase (325 records: substitutions every 9 bases, single-base and three-base deletions and insertions). The consequence agrees in 316 of 318 records and the residue in 219 of 219 substitutions on both strands. The two differences are naming: a deletion that removes a stop codon is `stop_lost` here and `inframe_deletion` in `csq`. Two substitutions next to a splice junction are annotated here and not by `csq`; a direct translation of the spliced sequence gives the same residues (P102T, T100I). The synthetic test found and fixed two errors that SARS-CoV-2 could not show: the alternate sequence was translated only up to its first stop (harmless for real genes, which have none inside), and an insertion on the minus strand was placed one base too far along the coding sequence.

Alleles that change the same residue as another PASS allele are flagged `shared_codon`. The notation of in-frame insertions and deletions was not compared with `csq`. Not tested: overlapping reading frames other than the ORF1ab slippage, genetic codes other than the standard one, a second contig, a GFF3 with Ensembl-style `transcript` features from a real annotation (only the generated ones), and BCF input (not supported).

**Joint effects of nearby alleles.** `bcftools csq` merges records on one haplotype using the genotype; minorcall's VCF has none, so the default is each allele alone. Two ways to get the joint effect from the reads were added and checked.

- *Observed codons* (`--bam`). On the 10% CleanPlex mixture, 530 codons touched by PASS substitutions were counted. The number of informative molecules and the count of each codon equal an independent `pysam` count in 12 of 12 codons checked, in both the dominant and the minor codons. A codon with an unpredicted residue is only reported as a joint effect if at least 5 molecules and 1% of the informative molecules show it: without that, 296 of 530 codons qualified, because at 4,000x a miscalled base seen in 3 or more molecules is common. With it, 1 codon qualifies, and it was not investigated further. Residues from errors still appear as small counts next to the real change.
- *Haplotype effects* (`--haplotypes`). The 136 haplotype-transcript effects of the same sample all agree with the alleles alone, as expected, since no two same-genome variants lie within one amplicon there. Because that cannot show the check works, it was tested on constructed cases with answers worked out independently: two substitutions in one codon (TGT) give C5S and C5W alone and C5R together (AGG); an insertion and a deletion 11 bases apart give frameshifts alone and, together, changed residues 35 to 38 with the stop codon at 37 lost, exactly as an independent translation gives. A real cis cluster (the HCMV mixtures, which have no GFF3 here) was not run.

**Density of PASS alleles (`MCDENS`).** Whether a dense run of PASS alleles marks the errors was measured on the CleanPlex mixtures (61 true variants and 5,591 errors, no allele-fraction floor). The number of other PASS alleles within 50 bp has median 3 for true variants and for errors (90th percentile 5 and 6); within 10, 20 and 100 bp the distributions are equally close, and errors called in both replicates look the same. The noise there is spread evenly, about one error per 40 bp, so every site is in a cluster. `MCDENS` is therefore reported as a plain number, `MCCLUSTER` is opt-in with no recommended threshold, and nothing is filtered on it. Other library types, with errors concentrated in misaligned or repetitive regions, may behave differently; that was not tested.

## Calling speed

Per-read heap allocations dominated the pileup loop: a full-read decode to read one base, a copy of BI and BD per read per column, and indel bookkeeping at the ~99% of columns with no indel. Removing them leaves output records byte-identical and cuts calling 199,040 reads at 1,000x on 12 threads from 6.6 s to 2.6 s (end to end with automatic preparation, 9.0 s to 4.6 s). `indel_usable_observations` and `missing_indel_qualities` now count only anchors where some alignment shows an indel. A second round keys reads and molecules by 128-bit hash, runs BI/BD estimation and the temporary-BAM rewrite on the worker threads, and fuses the preparation passes into one; on the same reads at 4 threads the end-to-end run falls from about 6.5 s to 1.9 s, with every VCF record and audit counter unchanged (floating-point fields compared to a relative 1e-9).

## Artefact evidence

Evidence for the strand rule and the three opt-in filters (harness not in the repository). Datasets, all with exact truth: the existing sheared-genome sets (1,000x clean, 1,000x with qualities inflated by Q10, 3,000x); and new amplicon-structured sets in which reads come from amplicon records (Midnight scheme, 29 amplicons of ~1,140 bp with log-normal yields and tagmentation-like sheared 2x150 reads, as in the real passage BAMs; and a short-amplicon set whose reads start at the amplicon ends, ART `-amp`, 139 amplicons of 250-300 bp), with four "one-amplicon" variants per spike set (present in only one of two overlapping amplicons). Artefacts were injected by editing bases of variant-free BAMs at sites 150 bp apart: `DUP` (one fragment cloned 6, 12 or 25 times, a duplicate-like error), `EDGE` (12 or 25 reads whose base lies within 6 bases of the read end), `STRAND` (12 or 25 forward-strand reads), `ONEAMP` (12 or 25 reads that only one of two overlapping amplicons explains), and true-like controls (4 to 16 random reads).

**Strand test.** Over every significant call in the simulations (346 true variants, 65 strand decoys): Fisher alone flags 6 true variants (1.7%), SOR above 3 alone 9, Fisher and SOR above 3 together 4; decoys caught 52, 59 and 51 of 65. Fisher flags what depth makes significant: a 20% insertion with 160 alternate reads at 3,000x (SOR 1.4) is flagged, and so are the consensus-level calls in the real passages. On the 13 real passages Fisher flags 817 of 3,149 significant alleles; requiring SOR above 3 as well restores 18 of them (SOR 0.4 to 2.9), among them C23525T at 78 to 98% in six passages (passage 12: 558 forward and 1,052 reverse alternate reads, Fisher p 6e-12) and three others above 20%. SOR above 3 alone would remove 400 more real calls that Fisher does not flag, and these recur across passages as often as PASS calls do (0.75 against 0.79), so `both` is the default and neither alone is.

**Artefact scenarios** (PASS records remaining of those present; "main" is c9e7724, the new default is Fisher and SOR above 3, "+3" adds `--artifact-filters independence,read-position,amplicon`). The end-to-end binary output matches the evidence-derived values exactly (0 differing records of 903,197).

| Library | Count | main | default | +3 |
|---|---|---|---|---|
| Sheared genome: 1,000x, 1,000x +Q10, 3,000x spike sets | spike recall | 197/256 | 198/256 | 198/256 |
| Same, 1,000x injected sets | DUP / EDGE / STRAND decoys | 10/36, 24/24, 1/24 | same | 0/36, 0/24, 1/24 |
| | false calls in spike, null, injected sets | 2, 0, 2 | 2, 0, 2 | 0, 0, 0 |
| Sheared 3,000x injected and null sets (offline, same INFO) | decoys of 35 | 14 | 14 | 1 |
| | error-test-passing true variants kept, of 117 | 116 | 117 | 117 |
| | false calls of 3 | 2 | 2 | 0 |
| Midnight amplicons 1,000x | spike recall | 40/64 | 40/64 | 39/64 |
| | DUP / EDGE / STRAND / ONEAMP decoys | 7/24, 16/16, 4/16, 8/32 | same | 0/24, 0/16, 4/16, 5/32 |
| Midnight amplicons 3,000x (offline) | decoys of 37 / true variants kept of 40 | 16 / 39 | 17 / 39 | 6 / 39 |
| Short amplicons (ends) 1,000x | spike recall | 29/48 | 30/48 | 30/48 |
| | DUP / EDGE / STRAND / ONEAMP decoys | 9/12, 0/8, 4/8, 7/20 | same | 8/12, 0/8, 2/8, 2/20 |

Recall by class (spike truth, all sets above): SNV 37/56, indel 1 bp 88/105, 2-16 bp 79/104 and 17-50 bp 62/103 for main; the default adds one in each of 2-16 bp and 17-50 bp; the three filters lose one 17-50 bp deletion that only one amplicon shows (`AMPLICON_BIAS`, a deletion Fisher also nearly flags). By AF (0.1-0.5%, 1-2.5%, 5-20%) the sheared sets give 46/96, 59/64, 92/96 for main and 46/96, 59/64, 93/96 with either change. `FRAGP` and `ENDP` on true variants: 2 and 5 of 346 fall below 0.001, all in the short-amplicon set, where every fragment of an amplicon shares its coordinates and duplicates cannot be told apart (`DUP` stays); none passes the read-position effect-size gate. `read-position` removes the two false calls of the sheared spike sets. One inspected (A>G at 17,006 in the 3,000x set) is the last base of 19 reads of a 13 bp, 20% deletion haplotype: the aligner leaves the deletion unplaced at the read end and scores the base as a mismatch, the artefact LoFreq shares. Alternate reads carrying an indel within 5 bp (a considered `NEARINDEL` field) separated nothing: no significant SNV in the simulations or the real passages had half of its alternate reads next to an indel, so it was dropped.

**Real passages** (13 BAMs of 125,000 to 370,000 read pairs, Midnight v2 scheme): PASS alleles main 2,332, new default 2,350, with the three filters 2,271. `read-position` removes 66 of 2,350 (34 of 1,517 outside passage 0, whose library differs: 32 calls, with a G>T cluster, and only 79% of its fragments lie inside a Midnight amplicon against 95.5 to 99.7% in the others), `independence` 6, `amplicon` 11. The alleles `read-position` removes recur across passages as often as the rest (0.74 against 0.78), so there is no evidence they are more artefactual than kept calls and the filters stay opt-in. Only 14% of PASS calls fall in an amplicon overlap with enough assignable molecules to be tested; a cluster at 28918-28981 (SARSCoV_1200_28/29) with alternate reads only in amplicon 29 is tested but already removed by the strand test. C23525T at 78 to 98% has no alternate reads in amplicon 24, consistent with a primer-site dropout; `--amplicon-max-af` keeps it.

**Amplicon scheme from reads.** Read starts and ends do not reveal the scheme in these tagmented libraries: 0.1 to 0.5% of forward read starts lie within 3 bp of a primer start. Fragments do respect it (95.5 to 99.7% lie inside one amplicon of the Midnight scheme and 3 to 30 times fewer fragments span its overlaps than span shifted control windows, in passages 1 to 33), so a scheme can be checked against a sample but was not inferred. Calling cost is unchanged within noise (8.3 to 9.1 s against 8.3 to 8.5 s on `nCoV_714_psg_27`, 4 threads).

## Reads that overhang a contig end

On the public influenza mixtures the reference is CDS-only, so reads starting at NA:1 carry an 8-21 bp leading soft clip. Extended BAQ aligned the clipped bases too, could not place them past the contig start, and set the quality of every aligned base to zero, so the alternate reads at NA:42 looked like certain errors (error probability 1 for 2,696 of 6,672 observations in one run, PERR = 1 at up to 30% allele fraction). htslib's own `calmd` BAQ and the native `lb` (which copies LoFreq's window logic) behave the same, which is why LoFreq misses the site. Soft-clipped bases beyond the contig ends are now excluded before the alignment model runs. On SARS-CoV-2 passage 27 the PASS set is unchanged and only evidence values for 110 candidates within about 150 bp of the genome start differ; on the influenza runs checked NA:42 T>C is recovered in 6 of 7, with at most one extra low-frequency PASS call per run at contig edges.

## Allele-fraction floors, profiles and the noise-floor question

`--min-af` / `--min-af-indel` add `LOW_AF` (declared in the header; `##minorcall_min_af`, `##minorcall_min_af_indel` and `##minorcall_profile` are written only when used) and `--profile surveillance|within-host|ultra-low` sets the floors (5%; 1%; SNV 0.25% and indel 0.5%). With no flag the output equals the previous build exactly: `compare.py --rtol 0` on the 1,000x simulated BAM and on passage 27, default and `--no-default-filter`, IDENTICAL (10, 20,930, 87 and 35,116 records), ignoring only the new FILTER header line and audit keys.

**Data.** 14 injected-error simulator datasets (7 presets x 2 seeds, 10 kb; 140 truth SNVs, 126 truth indels; the oracle names the cause of each false positive) and 9 influenza mixtures with truth (copy number 10^3/10^5/10^7 x expected 0.39/3.1/50%; 387 truth SNVs). Floors applied post hoc to PASS calls of a `--no-default-filter` run; LoFreq is its default PASS output with `lofreq indelqual`. Cells are true positives / false positives per dataset / precision / F1 (recall = TP / truth). Counts are small (simulator SNVs: 140), so differences of a few calls are not significant.

SNV, simulator pooled:

| floor | context | calibrated | LoFreq |
|---|---|---|---|
| none | 59 / 1.1 / 0.80 / 0.551 | 64 / 8.3 / 0.36 / 0.400 | 58 / 16.1 / 0.20 / 0.274 |
| 1% | 59 / 1.1 / 0.80 / 0.551 | 63 / 7.5 / 0.38 / 0.409 | 58 / 15.7 / 0.21 / 0.278 |
| 2% | 52 / 0.8 / 0.83 / 0.512 | 53 / 2.6 / 0.59 / 0.461 | 52 / 4.9 / 0.43 / 0.400 |
| 5% | 21 / 0.1 / 0.95 / 0.259 | 21 / 0.1 / 0.95 / 0.259 | 21 / 0.1 / 0.95 / 0.259 |

`mixed` preset, SNV false positives per dataset at none / 1% / 2% / 5%: context 0.5 / 0.5 / 0.5 / 0.0, calibrated 28.5 / 26.5 / 12.0 / 0.0, LoFreq 79.5 / 77.5 / 27.5 / 0.0.

SNV, influenza subset:

| floor | context | calibrated | LoFreq |
|---|---|---|---|
| none | 384 / 2.8 / 0.94 / 0.965 | 386 / 36.7 / 0.54 / 0.700 | 367 / 33.9 / 0.55 / 0.693 |
| 0.25% | 384 / 2.3 / 0.95 / 0.970 | 386 / 27.6 / 0.61 / 0.756 | 367 / 26.8 / 0.60 / 0.738 |
| 0.5% | 384 / 1.8 / 0.96 / 0.976 | 386 / 5.1 / 0.89 / 0.943 | 367 / 4.2 / 0.91 / 0.927 |
| 1% | 343 / 0.7 / 0.98 / 0.932 | 344 / 0.7 / 0.98 / 0.934 | 322 / 0.0 / 1.00 / 0.908 |
| 2% | 299 / 0.1 / 1.00 / 0.870 | 299 / 0.1 / 1.00 / 0.870 | 273 / 0.0 / 1.00 / 0.827 |
| 5% | 221 / 0.0 / 1.00 / 0.727 | 221 / 0.0 / 1.00 / 0.727 | 205 / 0.0 / 1.00 / 0.693 |

Indel false positives per influenza run (no truth indels; the indel calibration is changing separately, so only the shape matters): context model 42.0 / 13.7 / 2.1 / 0.3 / 0 at none / 0.25 / 0.5 / 1 / 2%, LoFreq 51.9 / 2.7 / 1.2 / 0.3 / 0. Simulator indels: F1 0.860 (none), 0.881 (0.5%), 0.819 (1%).

**Findings.** (a) The context model costs simulator recall only for true allele fractions of 0.5-2% (4-5 of 140 SNVs: 59 vs 63-64); the gap is 1 call at a 2% floor and none at 5%; on influenza it costs 2 of 387 at any floor. Below 2% its false-positive load is 7x (simulator) to 13x (influenza) lower, so F1 is higher at every floor below 2%. (b) Recipes: >=5%, any model with the 5% floor (0.0-0.1 false positives per dataset); 1-2%, context model with a 1% (influenza precision 0.98) or 2% floor; 0.1-0.5%, context model with 0.25-0.5% for SNVs and at least 0.5% for indels. (c) Ultra-low loads: with the context model 2-3 SNV false positives per 13 kb influenza run and 1.1 per 10 kb simulator dataset remain (of the 15 simulator ones, 8 amplicon and 7 hotspot artefacts), plus 14-42 indel false positives per influenza run below 0.5%; the calibrated model and LoFreq leave 27-37 SNV false positives per run. These recurrent errors are properties of the data and chemistry, not of one caller: in the 40-run influenza report 94 recurrent SNV alleles under the calibrated model (93 for LoFreq) account for most SNV false positives, and what the context model removes it learns from the sample itself, which is possible only when the artefact repeats across sites or contexts inside that sample. A hotspot that is recurrent only across samples cannot be resolved from one sample by any caller; replicates or a negative control are needed.

**Noise-floor estimator (negative result).** A truth-free estimator was tested: the upper edge of the highest allele-fraction octave whose count of PASS SNVs exceeds tau per 10 kb (tau 1, 2, 4), compared with the empirical floor (lowest floor with at most one false positive per 10 kb, or precision >= 0.9) on the 14 simulator datasets and 9 influenza runs, for both models. Log-correlation with the empirical floor was 0.26-0.44 (context) and 0.54-0.60 (calibrated); for tau 1-2 it over-estimated by 1.4-2.5 octaves because genuine low-frequency variants (every mixture) are counted as noise. Applied as an automatic floor (capped at 1.6%) it lowered F1: influenza context 0.965 to 0.875, simulator context 0.551 to 0.519. A depth- or dispersion-based floor only restates the model's own significance threshold. No estimator is therefore shipped and there is no `--auto-min-af`; the audit reports `noise_floor_estimate: null` and the counts of significant calls by allele fraction instead. Recurrence across passages was not used as evidence here: recurring SNVs and indels in a passage series can be reproducible artefacts of sequencing, alignment or indel-quality preparation, so persistence in passages 12 and 27 (83-97% of PASS SNVs seen in sibling passages at every floor) is, at most, weak concordance and justifies no setting.

**Not done.** `--control BAM` (negative-control filtering) was not implemented.
