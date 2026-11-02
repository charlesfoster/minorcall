# minorcall

`minorcall` calls low-frequency SNVs and short indels in viral sequencing data from one coordinate-sorted, indexed BAM and its reference FASTA. It writes VCF, BGZF VCF or BCF, plus an audit JSON that records settings, test counts and what was excluded. Its SNV error test follows the LoFreq 2.1.5 construction, with a sample-calibrated error model, and it needs no external program. Three downstream commands work on its output: `replicates`, `haplotype` and `annotate`.

## Build and run

```sh
cargo build --release          # needs a Rust toolchain and a C compiler (htslib is built from source)
./target/release/minorcall call --reference ref.fa --bam sorted.bam \
  --output calls.vcf.gz --sample SAMPLE --threads 4
```

More forms:

```sh
minorcall call -r ref.fa -b sorted.bam -o - --output-format bcf --audit calls.audit.json   # BCF to stdout
minorcall call -r ref.fa -b sorted.bam -o candidates.vcf --no-default-filter                # keep filtered candidates
minorcall call -r ref.fa -b sorted.bam -o calls.vcf --profile within-host                   # 1% allele-fraction floor
```

The BAM needs a `.bai` or `.csi` index and a `SO:coordinate` header; contig names and lengths must match the FASTA. File output writes `calls.vcf.gz.audit.json` next to the VCF; `--output -` streams VCF to standard output with no audit unless `--audit` is given. The report on stderr states the preparation steps, candidate and PASS counts, and notices about what was excluded; `--quiet` silences it.

## Options (`minorcall call`)

| Group | Options |
|---|---|
| Input and output | `-r/--reference`, `-b/--bam`, `-o/--output` (format from the extension, or `--output-format vcf\|vcf-gz\|bcf`), `--audit`, `-s/--sample` |
| Targeting | `--targets` (BED of regions to call), `--primers` (BED of primer positions to mask); both zero-based half-open, and primers are masked, not inferred |
| Read and call filters | `--min-mapq` 20, `--min-baseq` 10, `--min-depth` 10, `--min-alt-count` 2, `--alpha` 0.05 (family-wise), `--include-duplicates` |
| Calling goals | `--min-af`, `--min-af-indel`, `--profile surveillance\|within-host\|ultra-low` |
| Indels | on by default; `--no-indels` for substitutions only, `--max-indel-len` 50, `--keep-indelqual` (advanced: keeps supplied BI/BD instead of recalibrating, and warns) |
| Genotype (advanced) | `--genotype-min-af F`: also write a haploid `GT` (1 where the alternate fraction is at least F, else 0), for `bcftools consensus`. Not what minorcall is designed to report; it warns |
| Performance and output | `-t/--threads` 1 (output order is deterministic), `--no-default-filter` (also write filtered candidates), `-q/--quiet`, `--no-color` |

Short indels are called by default, because a substitutions-only default would silently miss events such as the spike furin-site deletion in cell-culture passages. They are the less validated half of the tool and the main source of low-fraction noise: one-base insertions and deletions beside homopolymer runs (polymerase or reverse-transcriptase slippage) recur at the same sites at 1 to 3% in amplicon and RT-PCR data. Indel records carry `HRUN`/`HRUNB`, the report counts the PASS indels that look like slippage, and you can drop them with `bcftools view -e 'INFO/HRUN>=3 && INFO/AF<0.03'`, or skip indels with `--no-indels`.

Indel qualities (BI/BD and `ai`/`ad`) and SNV base-alignment qualities are computed internally. Chunking, pileup depth limits and the other tuning values are fixed internals. The explicit preparation commands `calibrate-indels` and `alnqual` write tagged BAMs but are not needed for normal use.

## Output

One biallelic record per observed ALT, so a strong allele can PASS beside a noise allele at the same position. FORMAT is `DP:AD:OD:AF`; there is no genotype or phase set, and `QUAL` is `.` because a sequencing-error p-value is not the probability that the call is wrong. Default output holds PASS records only. Indels are left-normalised and padded; `RAWPOS` keeps the original anchor.

- **Every field is described in [docs/output-fields.md](docs/output-fields.md)**, including the `MCSQ` columns and the haplotype tables. **Key INFO fields.** `DP`, `AD`, `OD`, `AF` (ALT / usable molecules); `PERR`, `PCORR` (error-test tail, floored at 1e-30, and its Bonferroni-corrected value); `LPERR` (unfloored `-log10` tail, for ranking); `PMETHOD`; `SBP`, `SAF`, `SAR`, `SOR` (strand); `MBQ`, `MMQ`, `MAQ`, `MIQ`, `MIAQ` (mean qualities); `NFRAG`, `FRAGP`, `ENDD`, `ENDB`, `ENDP` (fragment and read-end evidence, descriptive only); for indels `UNSCORED`, `LINK`, and `HRUN`/`HRUNB` (length and base of the reference homopolymer run after the anchor, so slippage-prone events can be filtered, for example `INFO/HRUN>=3`); for SNVs inside a deletion `SD` (molecules that delete the base, which are not in `DP`) and `AFALL` (alternate over `DP+SD`, the fraction of all molecules); `AS_FILTER` repeats the allele's decision.
- **FILTERs.** `LOW_DEPTH`, `LOW_ALT`, `LOW_AF`, `ERROR_TEST`, `STRAND_BIAS`, `STAT_UNRESOLVED` (the conservative bound cannot decide), and for indels `INDEL_QUALITY_INCOMPLETE`, `NO_ALIGNMENT_QUALITY`, `ALIGNMENT_AMBIGUITY`.
- **Audit JSON.** Settings, test counts, candidate and PASS counts, excluded observations, the fitted error models, and `significant_calls_by_af`.

## Statistical approach

For each usable molecule the caller keeps base-call error `Pb`, mapping error `Pm` (MAPQ 0 counts as 0.5) and alignment error `Pa` (extended htslib BAQ for SNVs; native `ai`/`ad` for indels), merged as `Pe = 1 - (1-Pb)(1-Pm)(1-Pa)`. An ALT's count is tested against the Poisson-binomial tail of every usable molecule's `Pe` for that ALT: exact, or a conservative Chernoff bound (`PMETHOD=CHERNOFF_UPPER`) when depth times count exceeds 20 million updates. Indels use BI/BD at the anchor and the probability of any insertion or deletion there, an upper bound that is conservative at multiallelic sites and is not LoFreq's exact indel test.

`Pb` is learned from the sample. A context model fitted on its non-variant sites replaces the nominal quality with a rate per quality, reference base and ALT, scaled by read-oriented trimer, preceding bases, quality-cycle-strand and mate effects, and widened by a fitted site-to-site dispersion. Each site is scored with a model fitted on other 1 kb blocks (five folds), so nothing predicts itself, and a factor is used only if it improves held-out likelihood. The result is valid when qualities are over-confident. The fit is recorded in the audit.

The Bonferroni factor is three times the callable A/C/G/T reference bases for SNVs and twice that for indels. `STRAND_BIAS` needs a two-sided Fisher p-value below 0.001 and a GATK strand odds ratio (`SOR`) above 3, which keeps depth from flagging small imbalances. Overlapping mates of one pair count once, and disagreeing mates abstain.

For indels, widening by dispersion is not applied to alleles at 10% or more of the reads. Indels below 10% that fail only the error test (or the incomplete-quality flag) are rescued when their reads also carry a nearby variant of similar fraction (within 250 bp, tested with Fisher's exact test, corrected for the partners and indel tests examined; marked `LINK`). Absent linkage never removes a call.

## Allele-fraction goals and the single-sample limit

`--min-af F` (default 0, off) labels alleles with `AD/DP` below `F` as `LOW_AF`; nothing else about the call changes, and `--min-af-indel` sets a separate floor for indels. `--profile` bundles floors for a goal: `surveillance` 5%, `within-host` 1%, `ultra-low` 0.25% for SNVs and 0.5% for indels; explicit flags override a profile. The default floor is zero on purpose, so the output states only what the tests found (`##minorcall_min_af=0` records it). When many significant calls sit below 1%, the first notice of the terminal report says how many and how many a 1% floor would leave.

The report also states the SNV detection limit at the median depth, from the sample's own error rate and your filters (`--min-alt-count` or `--min-af` can raise it, and the report names whichever binds), and the share of callable bases where a true 1% or 5% allele has at least an 80% chance of enough alternate molecules; it warns when depth or a filter leaves 5% alleles out of reach; it counts sequencing error only, so a call above it can still be a library error.

Below about 1% the limit is the data. Recurrent site-specific errors at 0.2-0.9% (RT-PCR, polymerase, sequencing hotspots) look like real minor variants in one sample, for every caller, and the nominal family-wise error rate does not hold for amplification errors: a pure-reference CleanPlex sample gave about 700 PASS calls at default settings. A single sample can show that a call is unlikely to be a random sequencing error, but not that it is a real variant; confirm sub-1% calls with replicate libraries or a negative control.

## Downstream commands

`replicates` keeps alleles that PASS in several **technical replicates** of one sample (the same sample prepared or sequenced more than once). Do not use it on biological replicates, whose real variants differ. Call with `--no-default-filter` so filtered candidates count as evidence; `--min-replicates N` relaxes "all".

```sh
minorcall replicates rep1.vcf rep2.vcf -o concordant.vcf
```

`haplotype` counts patterns; it joins PASS alleles into blocks while enough molecules cover all of them (`--min-molecules`, `--max-span`) and counts the haplotypes those molecules show, with Wilson intervals; rare patterns are pooled as `other`, and blocks are not joined to each other.

```sh
minorcall haplotype --reference ref.fa --bam sample.bam --vcf calls.vcf -o haplotypes.tsv
```

`reconstruct` (experimental) fits a haplotype mixture to the PASS alleles and reports frequencies; same table format as `haplotype`. See `minorcall reconstruct --help`.

`annotate` (VCF, VCF.GZ or BCF in; VCF, VCF.GZ or BCF out) adds amino-acid consequences (`INFO/MCSQ`) from a GFF3 with CDS features, handling both strands, spliced and frameshifted genes (such as SARS-CoV-2 ORF1ab) and mature-peptide names; entries that differ only in the protein (ORF1a and ORF1ab) are merged. By default each allele is annotated alone against the reference, unlike `bcftools csq`, which merges records it takes to be on one haplotype. `--bam` adds the residues molecules actually show at each codon, and `--haplotypes` (with `--haplotype-effects`) applies the alleles of each `minorcall haplotype` result together. `--phase` does the haplotyping itself, with `haplotype`'s defaults, so one command is enough; keep using `haplotype` to change its settings or to keep the table.

```sh
minorcall annotate calls.vcf --reference ref.fa --gff genes.gff3 -o annotated.vcf
```

## Comparison with LoFreq 2.1.5

The SNV test is the same construction and matched LoFreq 2.1.5 on synthetic fixtures. The material differences:

- The base-error rate is learned from the sample (context model) instead of trusting the nominal quality. This cut false positives several-fold on influenza mixtures and injected-error simulations, but not on CleanPlex amplicon data at 2% or more, and it costs about 0.5-2% of true variants in very noisy simulations.
- Fixed Bonferroni families, a per-ALT strand rule (Fisher p-value and SOR), and overlapping mates counted once.
- Indels need no `lofreq indelqual` or `alnqual` step: BI/BD are recalibrated and `ai`/`ad` computed natively (up to 50 bp; LoFreq stops at 16 bp). The indel test is an event-type upper bound, not LoFreq's, and minorcall's indel caller has less validation than its SNV caller.
- Output follows VCFv4.5: `QUAL=.`, explicit PASS/filter names, one record per ALT, no `FILTER=.`.

LoFreq is the mature, widely used caller; minorcall is newer and its indel calling in particular has been validated only on the datasets in the validation notes.

## A consensus sequence

minorcall reports allele fractions in a mixed population and writes no genotype by default. For a consensus, `--genotype-min-af 0.5` adds a haploid `GT` (1 where the alternate fraction is at least 0.5, else 0), and `bcftools consensus` uses it only when told which sample and haplotype to read:

```sh
minorcall call -r ref.fa -b sorted.bam -o calls.vcf.gz --genotype-min-af 0.5
bcftools index calls.vcf.gz
bcftools consensus -f ref.fa -s SAMPLE -H 1 calls.vcf.gz > consensus.fa
```

Without `-s` and `-H 1`, `bcftools consensus` applies records whatever their `GT`. This is a convenience, not a genotype call: it is useful for building a consensus but is not what minorcall was designed for, and a 0 or 1 hides the fraction. Use only the PASS records (the default output).

## Verify and convert

`minorcall --version` prints the version and the git commit it was built from; the same string is in the VCF `##source` line and the audit, so a result can be traced to its build. Bad inputs (a missing file or index, a BAM aligned to a different reference, an output name that disagrees with the format) are reported before any work starts.

```sh
cargo test --offline
python3 -m unittest discover -s tests -p 'test_*.py'
bcftools norm -f ref.fa -c e calls.vcf -Ov -o normalized.vcf   # independent REF check
bcftools view -Ob -o calls.bcf calls.vcf
```

## Validation, provenance and licence

Output fields are in [docs/output-fields.md](docs/output-fields.md). Datasets, numbers and limits (including features removed because they did not help) are in [docs/validation.md](docs/validation.md). Benchmark scripts are not distributed yet and will ship with a release. Sources and third-party notices are in [docs/provenance.md](docs/provenance.md). Licensed under the [MIT licence](LICENSE); no LoFreq C source was copied.
