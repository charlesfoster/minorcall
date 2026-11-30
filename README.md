# minorcall

`minorcall` calls low-frequency SNVs and short indels in viral sequencing data from one coordinate-sorted, indexed BAM and its reference FASTA. It writes VCF, BGZF VCF or BCF, plus an audit JSON that records settings, test counts and what was excluded. Its SNV error test follows the LoFreq 2.1.5 construction, with a sample-calibrated error model; indels are counted by comparing reads with the haplotypes an allele implies; a control sample can be used to remove recurrent artefacts; and it needs no external program. Four downstream commands work on its output, typically run in sequence: `replicates` (keep alleles concordant across technical replicates), `consensus` (build a population consensus FASTA with low-depth BAM masking and optional IUPAC/chain output), `reconstruct` or `haplotype` (infer haplotypes across windows or count exact read-backed local patterns), and `annotate` (add amino-acid consequences for each allele and for reconstructed haplotypes).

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

## Install

Prebuilt packages are not available yet; build from source or use the container.

Cargo (needs Rust 1.87 or newer, a C compiler and cmake; htslib is built from source): `cargo build --release --locked` writes `target/release/minorcall`.

Docker: `docker build -t minorcall .` then `docker run --rm -v "$PWD":/data minorcall call -r ref.fa -b sorted.bam -o calls.vcf.gz`.

A bioconda recipe is in `packaging/bioconda/` for when a release is tagged.

## Options (`minorcall call`)

| Group | Options |
|---|---|
| Input and output | `-r/--reference`, `-b/--bam`, `-o/--output` (format from the extension, or `--output-format vcf\|vcf-gz\|bcf`), `--audit`, `-s/--sample`, `--platform auto\|illumina\|ont\|ont-r9\|ont-r10\|hifi\|clr` (default: told from the BAM; `hifi` runs the long-read models) |
| Targeting | `--targets` (BED of regions to call), `--primers` (BED of primer positions); both zero-based half-open. Rows for contigs absent from the reference FASTA are skipped (allowing multi-species BED files), erroring only when a non-empty BED matches zero reference contigs. In a primer, the bases of reads that start or end there are the primer and are not used, while reads that run through from a neighbouring amplicon are; indels are not called at primer positions. Primers are not inferred, but when the reads look like amplicons (most alignment ends pile up at a few positions) and no `--primers` is given, the report says so |
| Read and call filters | `--min-mapq` 20, `--min-baseq` 10 (20 for Nanopore reads), `--min-depth` 10, `--min-alt-count` 2, `--alpha` 0.05 (family-wise), `--include-duplicates` |
| Calling goals | `--min-af`, `--min-af-indel`, `--profile surveillance\|within-host\|ultra-low` |
| Indels | on by default; `--no-indels` for substitutions only, `--max-indel-len` 50. On Nanopore reads, indels of one or two bases below 40% need `--control` to PASS (see below) |
| Control samples | `--control BAM` (repeatable): a control prepared like the sample that cannot contain its variants; alleles it also carries are filtered `IN_CONTROL` |
| Genotype (advanced) | `--genotype-min-af F`: also write a haploid `GT` (1 where the alternate fraction is at least F, else 0), for external tools such as `bcftools consensus` (`minorcall consensus` works directly without `GT`) |
| Performance and output | `--max-depth` 100000 (deterministic molecule subsampling above the cap), `-t/--threads` 1 (output order is deterministic), `--no-default-filter` (also write filtered candidates), `-q/--quiet`, `-v/--verbose`, `--no-color`. The terminal shows one line per note; the full report, with the explanation under each, is written to `OUTPUT.log` (and to the terminal with `--verbose`) |

Short indels are called by default, because a substitutions-only default would silently miss events such as the spike furin-site deletion in cell-culture passages. They are the less validated half of the tool and a main source of low-fraction noise: one-base insertions and deletions beside homopolymer runs (polymerase or reverse-transcriptase slippage) recur at the same sites at 1 to 3% in amplicon and RT-PCR data. Indel records carry `HRUN`/`HRUNB`, the report counts the PASS indels that look like slippage, and you can drop them with `bcftools view -e 'INFO/HRUN>=3 && INFO/AF<0.03'`, or skip indels with `--no-indels`.

Error rates for substitutions and for indels are learned from the sample itself, in passes over the BAM before calling; no tags are needed, and nothing is written to disk except a temporary BAM in the system temp directory (deleted when the run finishes) when constant base qualities are rebuilt from the alignment. Chunking and the other tuning values are fixed internals; local pileup depth caps deterministically at `--max-depth` (default 100,000).

## Output

One biallelic record per observed ALT, so a strong allele can PASS beside a noise allele at the same position. FORMAT is `DP:AD:OD:AF`; there is no genotype or phase set, and `QUAL` is `.` because a sequencing-error p-value is not the probability that the call is wrong. Default output holds PASS records only. Indels are left-normalised and padded; `RAWPOS` keeps the original anchor.

- **Every field is described in [docs/output-fields.md](docs/output-fields.md)**, including the `MCSQ` columns and the haplotype tables. **Key INFO fields.** `DP`, `AD`, `OD`, `AF` (ALT / usable molecules); `PERR`, `PCORR` (error-test tail, floored at 1e-30, and its Bonferroni-corrected value); `LPERR` (unfloored `-log10` tail, for ranking); `PMETHOD`; `SBP`, `SAF`, `SAR`, `SOR` (strand); `MBQ`, `MMQ`, `MAQ` (mean qualities); `NFRAG`, `FRAGP` (fragment evidence, descriptive only), `ENDD`, `ENDB`, `ENDP` (distance of the base from the read ends, behind `READ_END`); for indels `IEQ` (Phred of the sample's error rate for that class of event), `REALN` (alternate molecules the aligner had written some other way), `UNDECIDED` (molecules that could not be counted either way), `LINK`, `HLINK` (long reads: the haplotype linkage that passed a small indel), and `HRUN`/`HRUNB` (length and base of the reference homopolymer run after the anchor, so slippage-prone events can be filtered, for example `INFO/HRUN>=3`); for SNVs inside a deletion `SD` (molecules that delete the base, which are not in `DP`) and `AFALL` (alternate over `DP+SD`, the fraction of all molecules); `AS_FILTER` repeats the allele's decision.
- **FILTERs.** `LOW_DEPTH`, `LOW_ALT`, `LOW_AF`, `ERROR_TEST`, `STRAND_BIAS`, `READ_END`, `STAT_UNRESOLVED` (the conservative bound cannot decide), `IN_CONTROL` with `--control`, and for Nanopore indels `SHIFTED_ALLELE`, `MESSY_LOCUS` and `SMALL_INDEL_NEEDS_CONTROL`.
- **Audit JSON.** Settings, test counts, candidate and PASS counts, excluded observations, the fitted error models, and `significant_calls_by_af`.

## Statistical approach

For a substitution, each usable molecule has a base-call error `Pb`, a mapping error `Pm` (MAPQ 0 counts as 0.5) and an alignment error `Pa` (extended htslib BAQ, for reads that have an indel or lie beside one that at least 2% of reads show; none otherwise), merged as `Pe = 1 - (1-Pb)(1-Pm)(1-Pa)`. An ALT's count is tested against the Poisson-binomial tail of every usable molecule's `Pe` for that ALT: exact, or a conservative Chernoff bound (`PMETHOD=CHERNOFF_UPPER`) when depth times count exceeds 20 million updates.

`Pb` is learned from the sample. A context model fitted on its non-variant sites replaces the nominal quality with a rate per quality, reference base and ALT, scaled by read-oriented trimer, preceding bases, quality-cycle-strand and mate effects, and widened by a fitted site-to-site dispersion. Base rates and context coefficients withhold the site's reference-block fold (up to 1 kb per block, scaled down for short targets; five folds). A factor is used only if it improves combined held-out likelihood. SNV dispersion is fitted once to residuals against those cross-fitted means, pooling all folds; factor selection and dispersion fitting are not fully nested. Sample-learned rates can compensate for over-confident qualities, while systematic library artefacts can remain. The fit is recorded in the audit.

Identified Nanopore data use the original high-depth SNV dispersion censor, shared by R9 and R10. Illumina, HiFi and unknown platforms retain their existing setting. The selected censor is recorded in the audit and VCF header.

The Bonferroni factor is three times the callable A/C/G/T reference bases that reach `--min-depth` for SNVs and nineteen times for indels (the classes of indel one site can show); bases too shallow to be called are not tests, so a panel that covers a tenth of the genome has a tenth of the tests. `STRAND_BIAS` needs a two-sided Fisher p-value below 0.001 and a GATK strand odds ratio (`SOR`) above 3, which keeps depth from flagging small imbalances. Overlapping mates of one pair count once, and disagreeing mates abstain. `READ_END` filters an SNV whose alternate bases lie nearer the ends of their reads than the other molecules' bases at the site (a primer or adapter remnant, or reads misaligned at their ends); a position where every read begins or ends is not flagged.

**Indels** are not judged from where the aligner put a gap. Every indel the alignments show at least twice becomes a candidate allele, left-aligned. For each read near a candidate, the bases running from an aligned position on the side with more of the read behind it, across the allele and the whole stretch of reference it can slide over, are compared with the sequence the reference predicts and the sequence the allele predicts (alone, together with up to four other candidates beside it, and in each combination with nearby candidates that at least 2% of the reads spanning the stretch, with 20 aligned bases either side, show together in their alignments; such an observed combination costs one supposed indel, however many it holds, so reads carrying two or three indels a few bases apart count for each of them). A read counts for the allele when that reading fits clearly better after paying a fixed cost for supposing an indel, and after allowing that the far end of a read may be sequence that does not belong there at all (an adapter, a chimera); it counts against it when the reference or another allele fits clearly better; otherwise it is left out. So equivalent gap placements, gaps the aligner wrote as mismatches or clipped off, and several alleles at one site are all counted the same way, up to `--max-indel-len`. The allele's molecule count is then tested, as for SNVs, against the probability that a molecule shows an event of that class by error: a rate per class (one base of a homopolymer run by base and run length; several bases of a run; a new-base insertion; other longer events by length and by whether they copy or remove a tandem repeat) learned from the sample's own non-variant sites, fitted on other contiguous reference blocks (up to 1 kb, scaled down for short targets) so that no site sets its own rate, shrunk towards a parent class by the number of sites behind it, and widened by the fitted site-to-site variation of each class.

Long reads use alignment-gap (CIGAR) indel calibration by default. `--experimental-indel-calibration` opts into slower calibration of one- and two-base indel errors with the same exact-allele molecule classifier used for testing. A deterministic, reference-only sample of at most 256 sites includes zero-error hypotheses; alternate strings share their physical site's weight, and both mean and variance withhold the tested reference block. Mapping and classification uncertainty are accounted for separately. `INULL` identifies classifier calibration or retained CIGAR calibration; `INULL_NSITES` and the audit report background coverage and fitted parameters. The experimental mode has improved some engineered and clinical indels, but its added runtime and limited real-data gain do not justify enabling it by default. Short reads and longer indels retain their existing calibration.

The widening is capped and is not applied to indels at 10% or more of the molecules; both choices trade errors against recall and are discussed in the validation notes. Indels below 10% that fail only the error test are rescued when their molecules also carry a nearby variant of similar fraction (within 250 bp, tested with Fisher's exact test, corrected for the partners and indel tests examined; marked `LINK`). Absent linkage never removes a call.

## Oxford Nanopore reads

minorcall calls substitutions and indels from Nanopore alignments (for example `minimap2 -ax map-ont`) with the same sample-learned error model. Name the platform and, for Nanopore, the chemistry (`--platform ont-r9` or `ont-r10`) when you know them: the error models are learned from the sample either way, but the settings that are decisions, not estimates (the long-read strand rule, when a one- or two-base indel needs a control, how near a copy a haplotype must be to be doubted, the lowest haplotype fraction) live in one table, `src/platform.rs`, so each platform can be tuned and reported on its own data (today every long-read platform has the same values). Without `--platform` the report and the audit say what had to be guessed. It tells the platform from the BAM, by the first rule that applies: `--platform`; paired reads are Illumina; the read-group platform (`PL:ONT`, `PL:PACBIO`, `PL:ILLUMINA`); a minimap2 preset in the header (`map-ont` or `lr:hq` for Nanopore, `map-hifi` or `map-pb` for PacBio); a median aligned length over 1 kb is long reads; else long reads at two or more insertions or deletions per aligned kb, counting only indel alleles carried by under half of the reads spanning them (so a reference far from the sample does not raise it) and only when the 20 most frequent indel positions hold under half of them (nanopore reads have 5 to 35 per kb, short accurate reads 0.1 to 0.3). The report states the platform taken, the rule that decided and the measured indel rate. PacBio HiFi reads (`--platform hifi`, or a PacBio read group or preset) run the long-read models; the report warns when an elevated indel rate or `map-pb` preset suggests legacy CCS/CLR rather than HiFi. Three things then differ from short reads:

- no alignment-quality model is applied (the short-read model fails or marks down reads that have indels, which is every Nanopore read);
- in a split read (one with a supplementary alignment: a chimera, or amplicons chained end to end) the 30 aligned bases beside the join are not used. They are the ends of the joined molecules (primer, adapter, the start of the next one) and appear as clusters of recurring minor alleles. A read that is only clipped, such as one whose primer was soft-clipped, loses nothing;
- the default `--min-baseq` is 20.

Indels need more care, because nearly every Nanopore read carries an indel error and the errors recur at the same sites. A candidate must be carried by 1% of the reads that span it with 8 aligned bases either side (2% for one or two bases), and a read counts for or against an allele only where it spans it that way: beside the end of an amplicon most reads stop short of an indel, and their last bases are the primer, which shows the reference whatever the template. Clipped bases of a long read are never compared. An indel within 10 bases of a dominant one (at least 50% of the reads spanning it) whose share of the reads spanning it is at most a fifth of the dominant's is filtered `SHIFTED_ALLELE` when it is the same event placed a few bases away (same kind and length, haplotypes at most 2 bases apart) or another length or position of it (its haplotype is fewer edits from the dominant's than from the reference), and so is a one- or two-base change of a homopolymer run whose molecules mostly have another length, when the run-length estimate below gives it at most a fifth of that length's share (the aligner places one deletion in several ways; shares come from the alignments over the whole contig, so chunking does not change the outcome); a candidate at a messy locus where at least 65% of covering molecules fit neither the reference nor the candidate (`OD`/`DP`) and more than twice as many carry other haplotypes as carry the candidate (`OD > 2 * alt`) is filtered `MESSY_LOCUS`; and an allele whose forward/reverse split departs from the strand ratio of all molecules at the site (two-sided binomial p < 0.05) is filtered `STRAND_BIAS` when `SOR` exceeds 2 or one strand holds under half the molecules that ratio predicts. Indels of one or two bases, mostly homopolymer slippage, recur at 5 to 20% in a single sample, so below 40% they are filtered `SMALL_INDEL_NEEDS_CONTROL` unless a `--control` clears them: the control must be deep enough that, carrying the allele at half the sample's fraction, it would show more of it than it does with probability 0.99 (`CTRL=absent`); where it shows the allele it is `IN_CONTROL`, and where it is too shallow to say (`CTRL=unclear`) the filter stays. In a homopolymer run, reads show the run one or two bases short or long so often (on R9.4.1, a fixed insertion in a run of five is shown exactly by a third of its reads) that the read comparison measures such an indel low. The sample's runs therefore give, per base and run length, how often reads show each length (cross-fitted over reference blocks, leaving out runs that look variant), and at a candidate run the shares of the true lengths are estimated by EM from the lengths all spanning reads show (`RLAF`, with the likelihood ratio `RLLR`); a read counts there only where it shows the reference bases either side of the run exactly. Without a control, an indel of one or two bases in a run passes when `RLAF` is at least 50%, or, in runs of up to six bases, above `RLMIN`: 0.15 (two-base runs), 0.05 (three- to six-base runs), or 2.5 times the 99th percentile of that length change's estimated share at the sample's runs of that length whose molecules mostly have the reference length, whichever is larger (`RLLR` at least 60 in both); outside homopolymers (no `>= 3`-base run within 2 bases), it also passes when its sample-fitted class error rate is clean (`IEQ` at least 30), allele fraction is at least 5%, and other-allele noise (`OD`/`DP`) is at most 0.15. Without a control, such an indel also passes when the reads carrying it are those of one haplotype (`HLINK`): a real minor indel sits on the reads that carry its haplotype's other variants, often kilobases away, while an error is scattered over all reads. For each substitution common in the sample (at least 3 reads and 1%) and each other candidate indel at least 20 bases away on the same reads, the reads with that allele (or, for an indel, without it) are compared with the rest for carrying the indel (one-sided Fisher exact test, corrected for the partners examined and for the candidate small indels in the genome); it passes when most reads of that group carry it (at least half the share of the other reads that fit the reference there) and the other reads seldom do (at most a fifth of that). Variants within 3 bases of the indel's homopolymer run, which change the run and its error rate on their haplotype, are never partners and, if linked, raise the share required. An indel that is the only difference of its haplotype over more than a read length cannot be rescued this way. Single-sample indel sensitivity depends strongly on size and sequence context; a 5% limit must not be assumed for homopolymer or variable-template events. Indels were tuned on R9.4.1 data; on R10.4.1 plasmid mixtures substitutions were found as on R9.4.1 (see [docs/validation.md](docs/validation.md#oxford-nanopore-r1041-plasmid-mixtures)), with a lower rate of recurring small indels, and on R10.4.1 and R9.4.1 spike amplicons of the same Twist mixtures both found the same truth (see [docs/validation.md](docs/validation.md#oxford-nanopore-spike-amplicons-on-r941-and-r1041)).

With `--experimental-indel-calibration`, a supported classifier null can clear the clean-context safeguard using its corrected statistical tests when its variance has at least 100 independent background coordinates and the local template has no common substitution in the event or its two-base flank. The existing homopolymer and other-allele limits remain. This path compares the 95% Wilson upper read-sampling bound with the 5% floor, allowing sampling variation around that target while reporting the observed AF unchanged. It is not a biological limit-of-detection claim. Variable-template contexts retain their safeguards and require further haplotype-context modelling.


Nanopore errors recur at particular sites, mostly on one strand and mostly as transitions, and the model's site-to-site variation is several times larger than on Illumina data. The report's detection limit includes it. The limit falls with depth and with newer chemistry. Expect a single sample to support calls down to about 2 to 5% at 500 to 1,000x on R9.4.1, and lower on R10.4.1 basecalled with SUP: at about 5,000x the held-out tuberculosis amplicon mixtures found every truth SNV (all at 2% or more) with reported limits of 0.3 to 0.7%, and at 40,000x the R10.4.1 plasmid mixtures found 35 of 56 alleles at 1% (see [docs/validation.md](docs/validation.md#held-out-ont-results-heldout_ont-minorcall-010)). That is still not the fractions of a percent that Illumina depth allows, so use `--control` where you can: a control from the same run removes what the library and the run share. Primer sequence is not template: clip primers before calling or give them with `--primers`, as for Illumina amplicons. Results on spike-in mixtures are in [docs/validation.md](docs/validation.md#oxford-nanopore-spike-in-mixtures).

**Constant base qualities.** Public archives often store reads with one quality value for every base (Nanopore runs in SRA, SRA Lite). When 99% of the sampled bases share one value, the report says so and `call` rebuilds the qualities from the alignment into a temporary BAM, for the sample and for each control: Q10 for a base in or within 3 bases of an indel, within 2 bases of another base's sporadic mismatch (one shown by under 5% of the reads at that position, so true variants do not mark their neighbours), or in a read with more than 6 differences per 100 aligned bases; Q30 otherwise. A base's own mismatch never lowers its quality. Short reads keep both classes and the error model learns their rates from the sample; Nanopore and HiFi reads keep only the Q30 class (their base-quality threshold is Q20), so the doubtful bases are left out of the counts. With real qualities, most bases below Q20 are of these kinds. On Nanopore tuning runs whose qualities were set to one value, calling without the rebuild raised pure-control PASS calls from 84 to 140 and lost 13 of 28 ARTIC truth SNVs; with it, 98 and 5 of 28, with no loss on the plasmid, Twist or indel sets. `haplotype` and `reconstruct` apply no base-quality threshold to constant qualities. Reads with no qualities at all (`*`) are refused.

## Allele-fraction goals and the single-sample limit

`--min-af F` (default 0, off) labels alleles with `AD/DP` below `F` as `LOW_AF`; nothing else about the call changes, and `--min-af-indel` sets a separate floor for indels. `--profile` bundles floors for a goal: `surveillance` 5%, `within-host` 1%, `ultra-low` 0.25% for SNVs and 0.5% for indels; explicit flags override a profile. The default floor is zero on purpose, so the output states only what the tests found (`##minorcall_min_af=0` records it). When many significant calls sit below 1%, the first notice of the terminal report says how many and how many a 1% floor would leave.

The report also states the SNV detection limit, from the sample's own error rate and your filters (`--min-alt-count` or `--min-af` can raise it, and the report names whichever binds): the allele fraction with an 80% chance of enough alternate molecules to pass the error test at a typical site, and at the harder tenth of sites (worked out at one site in eight, with each site's own expected errors and the sample's site-to-site variation), and the share of callable bases where a true 1%, 2% or 5% allele can pass; it warns when depth or a filter leaves 5% alleles out of reach; it counts sequencing error only, so a call above it can still be a library error. It also lists stretches inside covered sequence where the depth collapses to under 1% of the median (20 bases or more, with both flanks at 10% of the median or more): an amplicon that dropped out, a primer that failed to bind, or a deletion. An allele there cannot be assessed, and a missing alternate allele is not evidence that it is absent; the audit file lists them all.

Below about 1% the limit is the data. Recurrent site-specific errors at 0.2-0.9% (RT-PCR, polymerase, sequencing hotspots) look like real minor variants in one sample, for every caller, and the nominal family-wise error rate does not hold for amplification errors: the two pure-reference CleanPlex samples of the benchmark suite gave 598 PASS calls per run (360 SNVs, 238 indels) at default settings. A single sample can show that a call is unlikely to be a random sequencing error, but not that it is a real variant; confirm sub-1% calls with a control (`--control`), replicate libraries (`minorcall replicates`), or both.

## Control samples

```sh
minorcall call -r ref.fa -b sample.bam --control control.bam -o calls.vcf.gz
```

A control is a sample prepared and sequenced like the one being called that cannot contain its variants: the reference stock, a negative or pre-treatment sample, a clonal isolate. A site-specific artefact of the library or the chemistry is in the control too; a real variant is not. Every allele that passes the other filters is counted in each control by the same rules as in the sample, and is filtered `IN_CONTROL` when a control shows at least `--min-alt-count` molecules of it and could carry it at half the sample's fraction (it is cleared when a control carrying it at that fraction would show as few molecules as it does with probability below 0.01). Where the controls are too shallow to say, the allele is kept and marked `CTRL=unclear`. A control removes what recurs; replicates remove what does not (sporadic amplification errors), so the two complement each other. Never use a related sample as a control: every variant it shares with the sample would be removed.

## Downstream commands

A typical workflow runs the commands in order:

1. **`minorcall call`** on one sample (or on each technical replicate, followed by **`minorcall replicates`**).
2. **`minorcall consensus`** for a population consensus FASTA (applying variants at `--min-af`, masking `< --min-depth` from `--bam` or `--mask` BED, optional `--iupac-min-af`, `--trim-ns`, and UCSC `--chain` liftover).
3. **`minorcall reconstruct`** for viral quasispecies reconstruction across windows, consensus FASTA sequences (`--fasta`), and per-read assignments (`--read-assignments`) — or **`minorcall haplotype`** when you want direct, model-free physical counts of alleles spanned end-to-end by single molecules.
4. **`minorcall annotate`** to add amino-acid consequences per allele, with `--bam` for observed codons, or with `--haplotypes` and `--haplotype-effects` using the haplotype table from `reconstruct` or `haplotype`.

`replicates` keeps alleles that PASS in several **technical replicates** of one sample (the same sample prepared or sequenced more than once). Do not use it on biological replicates, whose real variants differ. Call with `--no-default-filter` so filtered candidates count as evidence; `--min-replicates N` relaxes "all".

```sh
minorcall replicates rep1.vcf rep2.vcf -o concordant.vcf
```

`reconstruct` fits a haplotype mixture to the PASS alleles, infers haplotypes and frequencies across overlapping windows, and is the main subcommand for multi-SNV or multi-window quasispecies reconstruction, FASTA consensus export, and per-read assignments. Both `reconstruct` and `haplotype` take `--platform` (told from the alignments as for `call`) and `--primers` (as for `call`). On Nanopore reads they skip the bases beside the join of a split read and substitutions within two bases of an indel of the same read, and use a wider default `--max-span` (four times the median aligned read length, from 2000 to 5000). On long reads `reconstruct` proposes the candidate that explains the most molecules (a chimeric or mismapped read no longer ends the search), protects carried seeds from hijacking across conserved stretches (using distinguishing sites and unseeded window fallbacks), enforces mutual exclusion across multi-allelic SNV columns at the same position, asks a haplotype that differs from another at fewer than 3 independent sites to carry at least 2% of the molecules, weights each molecule's posterior responsibility by the alleles it informs so frequencies approximate base shares, leaves out one-base indels and noisy or homopolymer two-base indels during phasing while keeping sample-clean two-base non-homopolymer indels (`IEQ` at least 25, `OD`/`DP` at most 0.15, `HRUN` at most 2; reads write the rest inconsistently, and the read-built consensus FASTA still carries them), leaves out alleles near heavily deleted bases while retaining called deletions of 3 bp or more and clean two-base deletions without nearby indel alleles (aligners can place those gaps in several ways), reports skipped unsupported/conflicting alleles in the summary, adds a haplotype (the best-fitting existing one plus the allele) for any called allele whose frequency the haplotypes found do not account for by more than the error rate, under the same acceptance test as any other haplotype, and reports haplotypes down to 0.25% of the molecules (`--min-haplotype-fraction`, 1% for short reads; 0.25% is devider's own minimum abundance, and left the 48 simulated sets and the near-pure Nanopore runs unchanged while recovering one more clone on the HiFi 10-clone mixture). With reads long enough to carry the whole haplotype (the 7 kb plasmid mixtures of the validation notes) `reconstruct` recovered both haplotypes exactly; chaining across kilobases is validated on simulated 10 kb Nanopore mixtures and HCV genomes (see [docs/validation.md](docs/validation.md#haplotypes-on-nanopore-reads)), while on amplicon reads primer sequence that was not clipped shows as a false haplotype unless `--primers` is given. See `minorcall reconstruct --help`.

```sh
minorcall reconstruct --reference ref.fa --bam sample.bam --vcf calls.vcf \
  -o haplotypes.tsv --fasta haplotypes.fa --read-assignments read_haplotypes.tsv \
  -t 4
```

`-t` / `--threads` speeds up `reconstruct` across contigs, candidate scoring, bootstrap intervals, and BGZF BAM decompression with deterministic output order (matching `-t 1`). `--fasta` defaults to read-backed consensus on long reads and called-site sequences on short reads. Select either explicitly with `--fasta-mode consensus|sites`. Consensus uses the reads assigned in each block and marks weakly supported bases `N`; the assignment table has a row for every block a read informs, with `primary` = `1` on one row per read (the assigned row with the most informative sites).

Long-read consensus also uses sample-trained run-length kernels to resolve uncertain short homopolymers, with strong likelihood and context guards. This adds one training pass over the BAM when exporting consensus FASTA. It improves sequence accuracy after assignment; it does not discover additional haplotypes. See [output fields](docs/output-fields.md#minorcall-reconstruct) for the correction rules.

`haplotype` is the model-free alternative for direct physical linkage: it joins PASS alleles into blocks only while enough single molecules span all of them end-to-end (`--min-molecules`, `--max-span`) and counts those exact spanning patterns with 95% Wilson intervals (pooling rare patterns and errors into `other`, without window chaining). Use it to inspect raw molecule support, *cis* vs. *trans* evidence without mixture-model assumptions, or local noise enrichment (`other`).

```sh
minorcall haplotype --reference ref.fa --bam sample.bam --vcf calls.vcf -o local_haplotypes.tsv
```

`annotate` (VCF, VCF.GZ or BCF in; VCF, VCF.GZ or BCF out) adds amino-acid consequences (`INFO/MCSQ`) from a GFF3 with CDS features, handling both strands, spliced and frameshifted genes (such as SARS-CoV-2 ORF1ab) and mature-peptide names; entries that differ only in the protein (ORF1a and ORF1ab) are merged. By default each allele is annotated alone against the reference, unlike `bcftools csq`, which merges records it takes to be on one haplotype. `--bam` adds the residues molecules actually show at each codon, and `--haplotypes` (with `--haplotype-effects`) applies the alleles of each `minorcall reconstruct` or `minorcall haplotype` result together. `--phase` runs local `haplotype` phasing itself with defaults, so one command is enough; run `reconstruct` or `haplotype` explicitly to reconstruct across windows, keep the haplotype table, or tune settings.

```sh
minorcall annotate calls.vcf --reference ref.fa --gff genes.gff3 -o annotated.vcf
minorcall annotate calls.vcf --reference ref.fa --gff genes.gff3 \
  --haplotypes haplotypes.tsv --haplotype-effects effects.tsv -o annotated.vcf
```

## Comparison with LoFreq 2.1.5

The SNV test is the same construction and matched LoFreq 2.1.5 on synthetic fixtures. The material differences:

- The base-error rate is learned from the sample (context model) instead of trusting the nominal quality. In the benchmark suite this gave 4.9 errors per run on the influenza mixtures against 91.8 for LoFreq with no allele-fraction floor (0.3 against 0.5 at a 1% floor). On CleanPlex amplicon data it gave 607 errors per run against 2,155 with no floor and 147 against 222 at 1%, and the counts are close at 2% or more (29.5 against 33.4 at 2%, or 43.6 with `--use-orphan`); it costs about 0.5-2% of true variants in very noisy simulations. LoFreq needs `--use-orphan` on amplicon data to keep reads that are not flagged as properly paired, so all comparisons here are run with it as well as at its defaults; with it LoFreq makes 2,331 errors per run with no floor and 249 at 1%, and finds as many or more true variants than minorcall there.
- Fixed Bonferroni families, a per-ALT strand rule (Fisher p-value and SOR), and overlapping mates counted once.
- Indels need no `lofreq indelqual`, `alnqual` or `viterbi` step and no tags: reads are compared with the haplotypes each allele implies, and tested against error rates learned from the sample, for events up to 50 bp (LoFreq scores alignments up to 16 bp). The test is not LoFreq's.
- Output follows VCFv4.5: `QUAL=.`, explicit PASS/filter names, one record per ALT, no `FILTER=.`.

- A control sample can be given (`--control`); LoFreq has a paired somatic mode but no control filter for single-sample calling.

LoFreq is the mature, widely used caller; minorcall is newer and has been validated only on the datasets in the validation notes.

## A consensus sequence

`minorcall consensus` builds a population consensus FASTA directly from the VCF/VCF.GZ/BCF (`PASS` records by default) without needing `bgzip`, `tabix`, `--genotype-min-af`, or `bcftools consensus`:

```sh
minorcall consensus --reference ref.fa --vcf calls.vcf --bam sorted.bam -o consensus.fa
```

Pass `--bam` so sites below `--min-depth` (default `10`, respecting `--primers`, MAPQ/BQ, and long-read junction/indel filters) are masked to `N` (`--mask-char N|-|lower`), rather than silently falling back to the reference; high-depth true deletions count toward depth so they are applied instead of masked. Optional flags include `--min-af 0.5`, `--indel-min-af`, `--no-indels`, `--iupac-min-af F` (opt-in frequency-driven IUPAC ambiguity codes), `--ambiguous-indel skip|mask`, `--mask BED`, `--trim-ns`, `--prefix` / `--name`, `--chain out.chain`, and `-t/--threads`.

For external `bcftools consensus` compatibility, `call --genotype-min-af 0.5` also writes a haploid `GT` (1 where the alternate fraction is at least 0.5, else 0):

```sh
minorcall call -r ref.fa -b sorted.bam -o calls.vcf.gz --genotype-min-af 0.5
bcftools index calls.vcf.gz
bcftools consensus -f ref.fa -s SAMPLE -H 1 calls.vcf.gz > consensus.fa
```

Use only the PASS records (the default output).

## Verify and convert

`minorcall --version` prints the version and the git commit it was built from; the same string is in the VCF `##source` line and the audit, so a result can be traced to its build. Bad inputs (a missing file or index, a BAM aligned to a different reference, an output name that disagrees with the format) are reported before any work starts.

```sh
cargo test --offline
python3 -m unittest discover -s tests -p 'test_*.py'
bcftools norm -f ref.fa -c e calls.vcf -Ov -o normalized.vcf   # independent REF check
bcftools view -Ob -o calls.bcf calls.vcf
```

## Validation, provenance and licence

Output fields are in [docs/output-fields.md](docs/output-fields.md). Datasets, numbers and limits (including features removed because they did not help) are in [docs/validation.md](docs/validation.md). The benchmark suite is in [`benchmarks/`](benchmarks/README.md): one command per dataset, pinned comparator versions, for example `pixi run python run.py cleanplex --minorcall /path/to/minorcall --label mybuild --threads 4 --jobs 2` (run from `benchmarks/` after `pixi install`). Sources and third-party notices are in [docs/provenance.md](docs/provenance.md). Licensed under the [MIT licence](LICENSE); no LoFreq C source was copied.
