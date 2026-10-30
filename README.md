# minorcall

`minorcall` is a standalone Rust library and CLI for **single-sample, low-frequency SNV and short-indel calling** from a reference FASTA and a coordinate-sorted, indexed BAM. It writes VCF, BGZF VCF (`.vcf.gz`), or BCF and an optional audit JSON file. Three downstream commands work on its output: `replicates` (concordance of technical replicates), `haplotype` (read-backed local haplotypes) and `annotate` (amino-acid consequences). None alters `viralhap`.

The `main` branch contains the earlier multithreaded caller, CLI, and empirical BI/BD calibration. `dev` additionally computes missing `lb` base-alignment and `ai`/`ad` indel-alignment qualities internally, or writes them with `minorcall alnqual`. Calling no longer needs the LoFreq executable. The SNV null model follows the central LoFreq 2.1.5 construction, with explicit differences in read handling, alignment quality, multiple testing, output semantics, and filters. The indel caller and empirical BI/BD calibration have limited biological validation; no LoFreq equivalence is claimed.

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

The CLI commands are `minorcall call`, `minorcall calibrate-indels`, and `minorcall alnqual`. Legacy invocation without a subcommand still means `call`. If `--output` is omitted, plain VCF streams to stdout. Output encoding is inferred from `.vcf.gz` or `.bcf`, otherwise plain VCF is used; `--output-format` can select `vcf`, `vcf-gz`, or `bcf` explicitly. For example:

```sh
minorcall call --reference ref.fa --bam sorted.bam --output calls.vcf.gz --threads 4
minorcall call --reference ref.fa --bam sorted.bam --output - --output-format bcf --audit calls.audit.json
minorcall call --reference ref.fa --bam sorted.bam --output candidates.vcf --no-default-filter
```

The default CLI emits PASS records only. `--no-default-filter` also emits filtered candidate records. `call` reports to stderr: a header, the preparation steps taken, a results table (candidates, PASS, and indel alleles needing review), notices that say what was excluded and where to look, and the output and audit paths. On a terminal it adds a live bar with genome position, ETA, and running PASS counts, and uses colour; `--no-color` and the `NO_COLOR` environment variable turn colour off. When stderr is not a terminal the same report is printed as plain ASCII without a live bar. `--quiet` prints nothing on success; errors are still reported and the exit status is unchanged. All counts shown are also in the audit JSON.

Use `--targets targets.bed` to restrict calling and `--primers primer-mask.bed` to mask bases. Both are zero-based, half-open BED3 files. Primer intervals are masks, not inferred trimming. `--amplicons` adds per-amplicon evidence without masking anything (see Artefact evidence). Use `--max-depth` to set a hard pileup limit; the command errors when this limit could truncate a column. Other options are shown by `minorcall --help`.

Use `--threads 4` to read independent indexed-BAM chunks in parallel. `--chunk-size 2000` is the default number of reference positions per task. Results are written in reference order, and at most twice the worker count of chunks are in flight. One thread remains the default because small viral genomes may not benefit from parallelism. The FASTA is still loaded in memory; each worker has its own indexed BAM reader and active-read cache.

The default SNV alignment mode computes extended htslib BAQ on a private copy of each read. Soft-clipped bases that overhang a contig end (a reference without UTRs, or reads running off a linear genome) are left out of the alignment-quality model, because they cannot be placed and would otherwise zero the quality of every aligned base. `--alignment-mode lofreq-lb` reads `lb` tags; when they are absent, the native pair-HMM computes them unless `--require-alnqual` is set. LoFreq-prepared `lb` tags can still be supplied for a differential comparison. The native `lb` implementation is source-informed and has small measured edge-quality differences from LoFreq. A BAM with missing base or mapping qualities has those observations excluded; the audit JSON counts them.

For short indels, enable `--call-indels`. The caller automatically estimates `BI`/`BD` sequencing-error qualities (replacing any already in the BAM unless `--keep-indelqual` is given) and missing `ai`/`ad` alignment qualities. The former uses context-homopolymer empirical calibration v1, whose estimates are capped at Q60 by default (`--indel-calibration-max-phred`); the latter uses a native banded glocal pair-HMM with LoFreq's Illumina transition parameters and sums equivalent indel placements, for events up to 50 bp by default. Existing valid `ai`/`ad` tags are preserved. Neither calibration nor the indel caller has been validated as a LoFreq Dindel replacement or for other sequencing technologies.

```sh
minorcall call --reference ref.fa --bam sorted.bam \
  --output indels.vcf.gz --call-indels --threads 4
```

For explicit preparation, `calibrate-indels` writes BI/BD and `alnqual` writes `lb`/`ai`/`ad`; each writes an indexed BAM and a JSON audit. `calibrate-indels` requires an indexed reference (`.fai`); `alnqual` reads the FASTA directly. Automatic preparation writes one temporary indexed BAM (when both BI/BD and `lb`/`ai`/`ad` are missing, a single pass adds all of them, and the audit gives that file as the output of both steps) and includes both summaries in the call audit. `--threads` also parallelises BI/BD estimation, tag writing, and BGZF compression of that file. `--require-indelqual` and `--require-alnqual` disable the respective automatic steps. BI/BD tags already on the reads are recalibrated by default; `--keep-indelqual` keeps them. The caller uses BI/BD and ai/ad at the base preceding a CIGAR I/D event; it does not substitute base quality for either indel or alignment quality. Molecules with missing or unresolved qualities, overlength events, or discordant mates are excluded from `DP`/`AD`/`AF` and counted in the audit. Each one is checked against each candidate allele separately: it can support an allele that matches the event it shows, and contradict an allele only if it aligns through that allele's right flank. `INDEL_QUALITY_INCOMPLETE` is added to an allele only if completing those molecules in the least or most favourable way (contradicting molecules as certain errors, supporting molecules as error-free) would change whether it passes. `UNSCORED` reports how many such molecules bear on each indel allele. The native ai/ad generator scores CIGAR events up to `--max-aligned-event` (default 50 bp, bounded by `--max-indel-len`; `--max-aligned-event 16` reproduces the inspected LoFreq implementation, which stops there). A longer event gets Q0 at its anchor, which means "not computed"; the read's shorter events keep their scores. What happens to such an event is set by `--long-indels`: `label` (default) scores it from CIGAR, BI/BD and MAPQ alone, requires at least 20 aligned bases on each side, and filters every such allele `NO_ALIGNMENT_QUALITY` (its `MIAQ` is `.`), so it is reported and counted for review but cannot PASS; `pass` lets the statistical filters decide; `off` excludes the molecules as unscored. Events that appear in at least two unscored molecules are listed in the audit as `abstained_indel_events`, with their size and share of eligible molecules, and the terminal warns when one reaches 1%. The 50 bp default rests on simulation: the quality of true long gaps matches that of 8-16 bp gaps and mis-placed gaps score Q0 (`docs/dev_validation.md`). LoFreq produces no tags beyond 16 bp, so there is no reference output to compare against; set `--max-aligned-event 16` to restore the LoFreq limit, above which `--long-indels` applies. `--max-indel-len` defaults to 50 and `--max-indel-shift` to 1000.

```sh
samtools faidx ref.fa
minorcall calibrate-indels --reference ref.fa --bam sorted.bam --output calibrated.bam
minorcall alnqual --reference ref.fa --bam calibrated.bam --output aligned.bam
minorcall call --reference ref.fa --bam aligned.bam --output indels.vcf.gz \
  --call-indels --require-indelqual --require-alnqual
```

## Rust API

```rust
use minorcall::{call_to_vcf, CallerConfig};
use std::path::Path;

let mut config = CallerConfig::default();
config.threads = 4;
config.call_indels = true; // missing BI/BD and ai/ad computed internally
let summary = call_to_vcf(
    Path::new("ref.fa"),
    Path::new("sorted.bam"),
    Path::new("calls.vcf"),
    None, // target BED
    None, // primer mask BED
    "SAMPLE",
    &config,
)?;
println!("{} passing SNVs; {} passing indels", summary.pass_alleles, summary.indel_pass_alleles);
# Ok::<(), anyhow::Error>(())
```

The API has no external process dependency. Memory is proportional to the loaded reference, capped pileup depth, each worker's active-read BAQ cache, bounded chunk results, and bounded pair-HMM state during alignment annotation. BCF output uses a temporary VCF on disk during conversion. At the configured depth limit, calling errors rather than downsampling.

## Statistical and output policy

For each usable molecule at a site, the caller separately retains base-call error `Pb`, mapping error `Pm` (`MAPQ=0` uses LoFreq's 0.5 special case), and alignment error `Pa`. Their merged null error is

`Pe = 1 - (1-Pb)(1-Pm)(1-Pa)`,

where `Pb` is the probability that a base of this quality over this reference base is read as the tested ALT through sequencing error alone. By default `Pb` is learned from the sample (next section); with `--no-snv-calibration`, or for any (quality, reference base) combination with too few observations, it is the nominal base-quality error applied in full to every ALT.

For each ALT, its observed molecule count is tested against the Poisson-binomial tail of **all** usable molecules' individual `Pe` values for that ALT. The usual case is an exact dynamic-programming tail. When depth times ALT count exceeds 20 million updates, the caller reports a conservative Chernoff upper bound and marks an undecidable result `STAT_UNRESOLVED`.

The SNV Bonferroni factor is three times the number of callable A/C/G/T reference bases after target and primer masking. The indel factor is twice that number, for insertion and deletion event-type families. For each observed indel allele, the test uses the probability of **any** insertion or deletion event at its raw anchor, an upper bound for selecting that allele. BI/BD, mapping, and `ai`/`ad` alignment uncertainty contribute separately. This is conservative in multiallelic contexts and is **not** LoFreq's exact indel test. `PERR` is the null-tail probability or stated upper bound; it is conservatively floored at `1e-30` so BCF Float conversion does not underflow to zero. `PCORR` is its corrected value. `LPERR` is the unfloored `-log10` of the same null tail (finite far below `1e-30`, e.g. hundreds) for ranking or thresholding candidates that tie at the `PERR` floor; it is the log of the conservative bound under `PMETHOD=CHERNOFF_UPPER`, and with the context model it is the exact tail times the same negative-binomial adjustment, so it never falls below `-log10(PERR)`. It does not affect `PERR`, `PCORR`, or any filter. `STRAND_BIAS` needs a two-sided Fisher exact p-value below `--strand-alpha` (default 0.001) and a GATK strand odds ratio (`SOR`) above `--sor-max` (default 3); `--strand-test fisher|sor|both` (default `both`) selects either alone. The p-value alone flags tiny imbalances at depth, including variants carried by nearly every molecule; `SOR` is an effect size that does not grow with depth. `LOW_DEPTH`, `LOW_ALT`, `ERROR_TEST`, `STRAND_BIAS`, and `STAT_UNRESOLVED` are distinct filters. The CLI emits PASS records by default; `--no-default-filter` also emits filtered candidates.

The VCF uses one biallelic record per observed ALT, including when several ALTs occur at the same position. This lets a strong allele remain `PASS` when a separate noise allele fails. `DP` counts all usable molecules; `AD` (`Number=R`) counts REF and the listed ALT; `OD` counts other observed alleles, so `sum(AD)+OD=DP`; `AF` (`Number=A`) is ALT/DP. `AS_FILTER` repeats the allele-specific decision. `QUAL` is `.` because a sequencing-error null p-value is not the VCF probability that the variant assertion is wrong. `FILTER=PASS` means filters were applied and passed; `FILTER=.` is never emitted. `REF` is checked against the FASTA and `POS` is one-based. Ambiguous reference positions are skipped.

Indels are left normalized against the FASTA and padded with the preceding base; a leading event uses the following base. `RAWPOS` records the original one-based pileup anchor. If equivalent normalized events occur at several raw anchors, the representative record is filtered `ALIGNMENT_AMBIGUITY` rather than merging incomparable denominators. Terminal I/D events without a usable pileup anchor are not called. For an indel candidate, reference molecules must align through its right flank; reads ending at the anchor or inside a proposed deletion are excluded from that candidate's `DP`. `DP` and `AF` refer to the raw anchor's eligible molecules, so equivalent normalized records can have different raw-depth semantics. Mixed viral populations do not receive synthetic diploid genotypes or phase sets. Local haplotypes belong in a separate inference output.

### SNV error calibration

Before calling, minorcall learns from sites that do not look like variants (no alternate base with at least 3 reads and 2% of the depth) how often a base of nominal quality `q` over reference base `r` is read as each other base. Each (`q`, `r`) cell with at least 1,000 observations gets a Beta-posterior upper bound on its total error rate (Jeffreys prior, mean plus two standard deviations), split across the three alternates by the observed, smoothed proportions. The test stays valid when qualities are over-confident (labelled Q40, wrong 1 time in 1,000) and uses the measured per-alternate rate rather than the full error for each alternate. Mapping and alignment errors are unchanged; sparse cells use the nominal rate.

The audit JSON records `snv_calibration`, including `observed_over_nominal` (about 1 means well calibrated; above 1, over-confident). `--snv-model nominal` (or `--no-snv-calibration`) restores the nominal model, and `--snv-model calibrated` the model described here without the context terms below.

### Context- and heterogeneity-aware errors

The default `context` model keeps the calibrated rate per (`q`, `r`, ALT) as the baseline and multiplies it by factors learned from the same non-variant sites: the read-oriented trimer and ALT (a reverse read shows the reverse complement, so "preceding" means in sequencing order), the two preceding bases, quality bin by cycle bin by strand, and strand/mate by ALT. The factors come from a Poisson log-linear fit by iterative proportional fitting, shrunk to one when data are sparse, and a factor is used only if it predicts held-out blocks better than the baseline.

Real error rates also vary from site to site beyond that. The model estimates the variance `phi` of a gamma multiplier on the sequencing-error rate from the sites themselves (negative-binomial counts, censored at 10 reads, assuming 0.1% of entries are missed real variants) and widens each ALT's tail to the negative-binomial tail with the same mean; the exact Poisson-binomial tail is multiplied by the ratio of the two tails, so counts at or below their expectation and the mapping/alignment error terms are untouched. With no over-dispersion (`phi` near 0) the test is the calibrated one. Automatic BI/BD calibration also bins indels by the base after the anchor and cross-fits over the same blocks. `--disable-context-model` (under Advanced; also on `calibrate-indels`) restores the simpler models, for comparison.

Nothing predicts itself: the reference is cut into 1 kb blocks assigned to five folds, and each site is scored with a model fitted on the other four (the calibrated rates are cross-fitted too, and one site contributes at most max(5, 1% of depth) mismatches per ALT to the fit). Training adds two extra passes over the BAM, about 1 s at 4 threads for a 30 kb genome. The audit JSON records `snv_context_model`: per-factor held-out log-likelihood gain, use and multiplier range, and `dispersion`.

With `--call-indels`, the same switch also makes the automatic BI/BD calibration split its homopolymer-length bins by the base after the anchor (the deleted base) and cross-fit them over the same blocks, with sparse cells shrunk to their length bin (`calibrate-indels --context` does this standalone; the method string becomes `context_homopolymer_base_crossfit_dispersion_v3` and the audit lists `insertion_cells` / `deletion_cells`). Indel errors cluster at particular sites far more than a pooled rate allows, so the same calibration pass also fits the gamma variance `phi` of the site-varying indel rate, separately for insertions and deletions and for runs of 1, 2, 3-4 and 5+ bases. Each non-variant anchor's event count is compared with the rate cross-fitted without its own fold (negative-binomial likelihood, counts above a few times the expectation censored, 0.3% assumed missed real indels), and `phi` is capped at 1. The indel tail is then widened exactly as for SNVs, except for alleles at 10% or more of the reads, which are tested without widening (otherwise real indels in long homopolymers at 10% or more were lost in HCMV strain mixtures; see `docs/dev_validation.md`). Indels below 10% that fail only the error test (or the incomplete-quality flag) are also rescued when their reads carry a nearby variant of similar fraction (a non-reference base within 250 bp), which a real indel on a haplotype does and an error does not (one-sided Fisher exact test, corrected for the partners examined and the number of indel tests; partners come from the reads, so the result does not depend on `--chunk-size`; the allele gets `LINK` in INFO and is counted under `linkage_rescued_indels` in the audit). Absent or weak linkage never removes a call, and `--disable-linkage-rescue` turns the rescue off. The audit JSON lists `dispersion` and `dispersion_loci` under `auto_indel_calibration`. On the influenza mixtures (the truth design lists SNVs only, so indel calls count as false positives, an upper bound) it cuts indel calls from 374 to 41 over 8 runs, and on injected-error simulations it costs about 3% of true indels; recurrence of an indel across sequential samples is not used as evidence that it is real, since recurrent indels can be reproducible sequencing, alignment or indel-quality artefacts. BI/BD tags already in the BAM (for example LoFreq's Dindel qualities) are replaced by minorcall's own calibration, so the dispersion model applies to every input. On two SARS-CoV-2 passage libraries the supplied Dindel qualities gave 648 and 64 PASS indels against 24 and 13 after recalibration, with identical SNVs; there is no truth set for these samples, so the extra calls are not shown to be false. `--keep-indelqual` uses the supplied tags (reads without tags are still calibrated).

### Artefact evidence

Every allele that passes the error test also reports how its supporting molecules compare with the site's other molecules: `SOR`; `NFRAG` and `FRAGP` (distinct fragment coordinates, and the probability that as few arise from the same number of random non-alternate molecules); `ENDD`, `ENDB` and `ENDP` (mean distance of the alternate base from the nearer alignment end, the same for other molecules, and the probability that random molecules lie as near the ends); and, with `--amplicons`, `AMPCOUNT` (`amplicon|alternate|other` for each amplicon that alone explains some molecules) and `AMPP`. The two Monte Carlo p-values use 2,000 fixed-seed draws from the site's own molecules, so they do not depend on thread count and cannot fall below 0.0005. Because the null is the site itself, libraries in which many fragments legitimately share coordinates need no adjustment.

Three filters use this evidence and are off unless named in `--artifact-filters`, a comma-separated list:

- `independence` (`LOW_INDEPENDENT_SUPPORT`): `FRAGP` below `--independence-alpha` (0.001), as for unflagged PCR duplicates carrying an error. It assumes sheared libraries and warns when enabled: in amplicon libraries many true molecules share fragment coordinates, and in an influenza amplicon benchmark it removed about a third of the true variants while removing 5.7% of the false positives.
- `read-position` (`READ_POSITION_BIAS`): `ENDP` below `--position-alpha` (0.001) and `ENDD` at most `--position-ratio` (0.5) times `ENDB`. The ratio keeps the depth-driven p-value from flagging small shifts.
- `amplicon` (`AMPLICON_BIAS`, needs `--amplicons`): among amplicons that each have at least `--amplicon-min-molecules` (20) molecules that only they can explain, the highest and lowest alternate fractions differ with Fisher p below `--amplicon-alpha` (0.01), the lowest is at most `--amplicon-ratio` (0.2) times the highest, and the highest is at most `--amplicon-max-af` (0.5), so a variant that one amplicon carries in most molecules (a primer-site mutation that made the other drop out) is not filtered. A site that only one amplicon covers, or whose molecules lie inside an overlap, is never filtered.

`--amplicons` takes a BED of whole amplicons (BED3/BED4, primers included) or an ARTIC-style six-column primer scheme whose `+` and `-` primers with the same name (less `_LEFT`/`_RIGHT` or `_F`/`_R` and `_alt`) are paired; primers without a partner are ignored and counted. A molecule is assigned to an amplicon only if its fragment lies inside that amplicon and no other (within 10 bp). The evidence is computed only for alleles that pass the error test; the audit JSON counts alleles carrying each filter and those it alone removed.

### Goals: `--min-af`, `--profile` and the single-sample limit

`--min-af F` (default 0, off) states the lowest allele fraction you care about: alleles whose `AD/DP` is below `F` get the filter `LOW_AF` and do not PASS. Nothing else changes (`DP`, `AD`, `AF`, `PERR`, `PCORR`, `LPERR` and every other filter are as without it); `--min-af-indel` sets a separate floor for indels. A `--profile` is a documented bundle of that floor, not another model; explicit flags override it:

| `--profile` | floor | meant for |
|---|---|---|
| `surveillance` | 5% | consensus-level changes, transmission |
| `within-host` | 1% | within-host minor variants |
| `ultra-low` | SNV 0.25%, indel 0.5% | variants below 1%; needs replicates or a negative control |

Measured on the influenza mixtures and the injected-error simulator, the context model makes an allele-fraction floor cheap above about 1-2% and the floor is what separates the goals (tables in `docs/dev_validation.md`). Below 1% the limit is the data, not the caller: recurrent site-specific errors at a constant 0.2-0.9% (RT-PCR, polymerase and sequencing hotspots) look exactly like real minor variants in any one sample, for every caller. In our benchmarks LoFreq at its defaults made as many or more false positives than minorcall (influenza subset, SNV false positives per run at no floor: LoFreq 33.9, calibrated minorcall 36.7, context model 2.8; mixed simulator preset, per dataset: LoFreq 79.5, calibrated 28.5, context 0.5). `ultra-low` therefore prints, and its help says, that its calls must be confirmed with replicate libraries or a negative control.

The default floor is zero on purpose, so the output states only what the statistical tests found, and the VCF header records `##minorcall_min_af=0`. When no floor is set and many significant calls sit below 1%, the first notice of the terminal report says how many, and how many a 1% floor would leave. On CleanPlex amplicon mixtures a pure-reference sample gave about 700 PASS calls at the default `alpha`, mostly at 0.5-3%; the nominal family-wise error rate does not hold for amplification errors in a single sample (`docs/dev_validation.md`). Allele fractions in the VCF are written as fixed decimals (`AF=0.00726257`); p-values stay in scientific notation, which `bcftools` filters on correctly.

No per-sample "noise floor" is estimated: counting significant calls by allele fraction cannot separate genuine low-frequency variants from artefacts, and an automatic floor built on it lowered F1 (see the validation notes). Instead the audit JSON has `significant_calls_by_af` (alleles that pass every filter except `LOW_AF`, per allele-fraction band and per 10 kb, SNV and indel separately, plus how many `--min-af` removed), and the terminal report prints a notice when at least three such calls and at least one per 10 kb lie below 1%.

### Replicates, haplotypes and amino-acid changes

```sh
# technical replicates of one sample: keep alleles that PASS in all (or --min-replicates N) of them
minorcall replicates rep1.vcf rep2.vcf -o concordant.vcf
# local haplotypes from the PASS alleles and the reads that span them
minorcall haplotype --reference ref.fa --bam sample.bam --vcf calls.vcf -o haplotypes.tsv
# amino-acid consequences from a GFF3 (INFO/MCSQ)
minorcall annotate calls.vcf --reference ref.fa --gff genes.gff3 -o annotated.vcf
```

**`replicates`** is for **technical replicates only** (the same sample prepared or sequenced more than once). Biological replicates differ in their real variants, and requiring concordance would delete them. Run `call` with `--no-default-filter` so filtered candidates are in the evidence. The output has one sample column per replicate (`DP:AD:AF:FT`), `NREP`, pooled `AF`, the weakest `PCORR`, and filter `REPLICATE_SUPPORT` for alleles that PASS in too few replicates. It removes errors that differ between replicates (on CleanPlex amplicon mixtures about 700 per run became 17-35); systematic errors such as homopolymer stutter and primer-site artefacts reproduce in every replicate and stay. Allele-fraction agreement between replicates is reported (`REPHET`) and deliberately not filtered on: at low template copy number true variants disagree as much as shared errors do. Requiring all replicates also loses a variant that one replicate misses by chance or dropout; with three or more replicates `--min-replicates N-1` keeps those.

**`haplotype`** joins PASS alleles into blocks while enough molecules (`--min-molecules`, default 10) cover all of them, then counts the haplotypes those molecules show. A haplotype frequency is a plain count with a Wilson interval over molecules that spanned the whole block; nothing is inferred for molecules that did not. Blocks are bounded by what one fragment spans (`--max-span`, default 500 bp), overlapping blocks are kept, and phase between blocks is not claimed. Patterns below `--min-haplotype-molecules` (5) or `--min-haplotype-fraction` (1%) are pooled as `other`, because a haplotype rarer than the error rate of the alleles it combines cannot be told from an error. Alleles that share a position are skipped. Each allele's window is read again, so run time grows with the number of alleles (about a minute for 700 alleles at 4,000x).

**`annotate`** applies each allele to the coding sequence of every overlapping transcript, translates both versions and compares the proteins, so substitutions, in-frame indels, frameshifts and stop or start changes come out of one rule. GFF3 with CDS segments sharing an ID (NCBI) or sharing a transcript Parent (Ensembl, `bcftools csq` style) is read directly, on either strand, and CDS made of several segments (spliced genes, or the overlapping segments of a ribosomal frameshift such as SARS-CoV-2 ORF1ab) are built as listed; mature-peptide features give nsp-level names. `INFO/MCSQ` entries read `allele|consequence|gene|protein|strand|aa_change|cds_change|codon_change|peptide|shared_codon|obs_n|obs_residues`. Non-coding alleles get no entry. `INFO/MCDENS` is the number of other PASS alleles within `--cluster-window` bases (default 50); it is descriptive, and `--cluster-min N` also sets `MCCLUSTER` but has no default, because on CleanPlex data real variants and errors had the same density (`docs/dev_validation.md`).

By default each allele is annotated **alone** against the reference, and `shared_codon` lists other PASS alleles that change the same residue. This differs from `bcftools csq`, which merges records it takes to be on one haplotype from the genotype column; `minorcall` writes no genotype, so it does not assume one, and the joint effect of alleles carried together comes from the reads instead:

- **`--bam`** adds `obs_n` (molecules that show the whole codon) and `obs_residues` (the residues they encode, as `residue:molecules` joined by `&`) to each substitution, so a codon hit by several alleles shows what is actually on the molecules, with noise appearing as small counts next to the real change. `--codon-table` writes every observed codon. A molecule is a read pair; mates that disagree, deletions inside the codon and low-quality bases make it uninformative for that codon.
- **`--haplotypes haplotypes.tsv --haplotype-effects effects.tsv`** applies all the alleles of each haplotype from `minorcall haplotype` together and writes the combined consequence next to what each allele does alone, marked `differs` when the combination changes the outcome (compensating frameshifts, two substitutions in one codon encoding a different residue, a new stop).

`--write-csq-gff` writes a gene/mRNA/CDS GFF3 that `bcftools csq` accepts, for an independent check; compare record by record, since `bcftools csq` merges all records of a single-haplotype VCF. Evidence and limits are in `docs/dev_validation.md`.

## Compatibility and intentional differences

| Area | LoFreq 2.1.5 | minorcall dev |
| --- | --- | --- |
| SNV evidence | Base, mapping, LoFreq BAQ; optional source quality | Base, mapping, htslib BAQ by default or LoFreq `lb`; no source quality |
| Base-quality trust | Nominal quality taken as the error rate | Sample-calibrated per (quality, reference base, ALT) from non-variant sites; nominal fallback and `--no-snv-calibration` |
| Error test | Poisson-binomial with early stopping/approximations | Exact tail under work budget, conservative bound beyond it |
| Multiplicity | Dynamic or supplied Bonferroni factor | Fixed three times callable reference bases |
| Strand filtering | LoFreq post-call filter and correction options | Per-ALT Fisher p-value and SOR effect size; optional read-position, fragment-independence and amplicon-balance filters |
| Overlapping mates | Native pileup counts both in tested fixture | Same-QNAME/read-group overlapping mates count once; disagreement abstains |
| Missing base Q=255 | Installed LoFreq warned and capped it to Q93 in tested fixture | Observation excluded and counted |
| Output | Historically puts null-test Phred in QUAL; may use `FILTER=.` for raw calls | VCFv4.5, `QUAL=.`, null test in INFO, explicit PASS/failed filters |
| Indels | Optional when BI/BD and alignment qualities are available; `ai`/`ad` only up to 16 bp | Experimental, internal empirical BI/BD calibration and native ai/ad (up to 50 bp by default, `--max-aligned-event 16` reproduces LoFreq) or supplied tags; event-type test; left-normalized VCF |

The default thresholds also differ: `minorcall` uses minimum MAPQ 20, base Q 10, depth 10, ALT molecules 2, and family-wise alpha 0.05. Differential runs set matching LoFreq thresholds and a fixed Bonferroni factor where stated. See [baseline validation evidence](docs/validation.md), [indel validation](docs/dev_validation.md), [native alignment-quality validation](docs/native_alnqual_validation.md), the [supplied real-sample comparison](docs/real_sample_comparison.md), and [source/licensing provenance](docs/provenance.md).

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

`benchmarks/run_sweep.py` requires the installed `lofreq`, `samtools`, and `bcftools`. `minorcall` itself requires none of these executables. For publication, MIT is proposed for the crate; see [LICENSE](LICENSE). No LoFreq C files or bundled third-party source were copied into this crate.
