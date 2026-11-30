# Output fields

Every field `minorcall` writes, with its meaning. The INFO, FORMAT and FILTER tables below are taken from the VCF headers the tools write, so they match the code; the notes after them say how to read the fields. `minorcall call` writes the first set, `annotate` adds three INFO fields, `haplotype` and `reconstruct` write haplotype tables (with optional FASTA and per-read assignment outputs from `reconstruct`), and `replicates` writes its own VCF fields.

`DP`, `AD`, `OD` and `AF` count **molecules**, not reads: the two mates of a pair count once, and mates that disagree on the base are set aside. On long reads, substitution callers also skip bases within 30 bp of a split-read join and within 2 bp of an alignment indel. `AF` is the alternate count over the molecules that have a base at the site; for a substitution inside a deletion see `SD` and `AFALL`.

## `minorcall call`

### INFO

**Counts and fractions**

| ID | Number | Type | Meaning |
|---|---|---|---|
| `DP` | 1 | Integer | Usable molecule depth after overlap collapse |
| `AD` | R | Integer | Reference then listed alternate molecule depths; excludes other alleles |
| `OD` | 1 | Integer | Depth of other observed alleles at this site |
| `AF` | A | Float | Alternate molecule fraction among usable molecules |
| `SD` | 1 | Integer | SNVs: molecules with a deletion spanning this base. They have no base here, so they are not in DP/AD/AF; present only when there are some |
| `AFALL` | A | Float | SNVs: alternate molecules over DP plus SD, the fraction of all molecules over the site; present only when SD is |

**Error test**

| ID | Number | Type | Meaning |
|---|---|---|---|
| `PERR` | A | Float | Upper-tail probability, or a conservative bound on it, of the alternate molecule count under the error null; conservatively floored at 1e-30 for BCF Float round trips |
| `PCORR` | A | Float | Bonferroni-corrected PERR capped at one |
| `QVAL` | A | Float | Benjamini-Hochberg q-value of `PERR` over every tested allele of its kind (SNVs over three alleles per tested base, indels over their own tests). Reported only: PASS uses `PCORR` (Bonferroni). On Nanopore data a call at q < 0.05 but `PCORR` > 0.05 is mostly a false call (the error null is not calibrated in its tail), so filter on it only to trade precision for recall |
| `LPERR` | A | Float | Unfloored -log10 of the PERR null tail for ranking, finite far below 1e-30; the log of the conservative bound for CHERNOFF_UPPER; with the context model's site-level variation it is the exact tail times the negative-binomial to Poisson tail ratio, so it can exceed -log10(PERR) where PERR is floored |
| `PMETHOD` | A | String | EXACT Poisson-binomial tail or CHERNOFF_UPPER bound |

**Strand**

| ID | Number | Type | Meaning |
|---|---|---|---|
| `SBP` | A | Float | Two-sided strand-bias p-value against the reference (SNVs) or other (indels) molecules; with `--primers`, stratified by amplicon (see below) |
| `SAF` | A | Integer | Forward-strand alternate molecule count |
| `SAR` | A | Integer | Reverse-strand alternate molecule count |
| `SOR` | A | Float | GATK strand odds ratio of the alternate against the other molecules (standardised to the alternate molecules' amplicons with `--primers`); large values mean a strong strand imbalance regardless of depth |
| `LINKX` | 1 | String | SNVs exempt from `STRAND_BIAS`/`READ_END` by linkage, as `POSBASE:a/b:c/d:p` (see below) |
| `LINKXF` | 1 | String | The filters `LINKX` lifted, joined with ampersands |

**Mean qualities of the alternate molecules**

| ID | Number | Type | Meaning |
|---|---|---|---|
| `MBQ` | A | Float | Mean alternate base-call Phred quality |
| `MMQ` | A | Float | Mean alternate mapping Phred quality |
| `MAQ` | A | Float | Mean alternate alignment-contribution Phred quality |
| `IEQ` | A | Float | Indels: Phred of the sample's error rate for this class of event (kind, length, and homopolymer or tandem context), fitted on other reference blocks |
| `INULL` | A | String | Indel error-model source: default `CIGAR_CF` retains a block-withheld alignment-gap mean with pooled variance; with `--experimental-indel-calibration`, `CLASSIFIED_CF` withholds the tested reference block from its classifier-matched mean and variance |
| `INULL_NSITES` | A | Integer | For `CLASSIFIED_CF`, physical reference coordinates supporting its variance stratum after withholding this fold. Below 100, variance is borrowed and the new clean-context safeguard does not apply |
| `REALN` | A | Integer | Indels: alternate molecules whose alignment does not show the allele but whose bases fit it and not the reference |

**Read-level evidence (`READ_END` filters SNVs on the last three)**

| ID | Number | Type | Meaning |
|---|---|---|---|
| `NFRAG` | A | Integer | Distinct fragment coordinates among the alternate molecules |
| `FRAGP` | A | Float | Probability that as few distinct fragment coordinates arise when the same number of non-alternate molecules is drawn at random; small values mean duplicate-like support |
| `ENDD` | A | Float | Mean distance of the alternate base from the nearer end of its read as sequenced (clipped bases included), capped at 75 |
| `ENDB` | A | Float | The same mean distance among the non-alternate molecules (of the alternate molecules' amplicons, with `--primers`) |
| `ENDP` | A | Float | One-sided probability that random non-alternate molecules (of the same amplicons, with `--primers`) lie as near the read ends as the alternate molecules do |

**Indels**

| ID | Number | Type | Meaning |
|---|---|---|---|
| `VARIANT_TYPE` | 1 | String | Indel type INS or DEL |
| `UNDECIDED` | 1 | Integer | Indels: molecules at the site left out of DP because they fit the allele and its absence about equally or their mates disagree |
| `HRUN` | 1 | Integer | Indels: length of the reference homopolymer run that starts at the first base after the VCF anchor, to filter slippage-prone events (for example INFO/HRUN>=3) |
| `HRUNB` | 1 | String | Indels: the base of that run; an insertion or deletion made of this base extends or shortens the run |
| `LINK` | 1 | String | Linkage rescue: nearby SNV position, indel reads with its alternate allele / indel reads, other reads with it / other reads, corrected p |
| `HLINK` | 1 | String | Long reads: an indel of one or two bases below 40% passed by linkage to a haplotype instead of a control, as `PARTNER:a/b:c/d:r:p` (see below) |
| `CTRL` | 1 | String | With `--control`, for alleles passing every other filter: `absent` (a control carrying the allele at half the sample's fraction would show more of it, p < 0.01), `present` (a control shows it and may carry it at a comparable fraction), or `unclear` (too shallow to say) |
| `CDP` | 1 | Integer | Molecules at the site in the control that shows the most of the allele |
| `CAD` | A | Integer | Molecules with the allele in that control |

**Bookkeeping**

| ID | Number | Type | Meaning |
|---|---|---|---|
| `AS_FILTER` | A | String | Per-alternate filters joined with ampersands; PASS means all tests passed |

### FORMAT (one sample column)

With `--genotype-min-af F` a `GT` field leads the column: `1` where the alternate fraction is at least `F`, otherwise `0`, haploid. It is declared in the header only then, together with `##minorcall_genotype_min_af`. It exists for `bcftools consensus -s <sample> -H 1`; it is not a genotype call of an individual, and the program warns when it is requested.

| ID | Number | Type | Meaning |
|---|---|---|---|
| `DP` | 1 | Integer | Usable molecule depth |
| `AD` | R | Integer | Reference then listed alternate molecule depths; excludes other alleles |
| `OD` | 1 | Integer | Depth of other observed alleles at this site |
| `AF` | A | Float | Alternate molecule fraction |

### FILTER

| ID | Meaning |
|---|---|
| `LOW_DEPTH` | Usable molecule depth is below the configured minimum |
| `LOW_ALT` | Alternate molecule count is below the configured minimum |
| `LOW_AF` | Alternate molecule fraction is below the configured minimum allele fraction (--min-af) |
| `ERROR_TEST` | Bonferroni-corrected sequencing-error test exceeds alpha |
| `STRAND_BIAS` | Strand imbalance (within amplicons, with `--primers`): `SBP` below strand alpha and, unless the strand test is fisher, `SOR` above sor_max; SNVs with `LINKX` are exempt. Long reads also: forward/reverse split departing from the strand ratio of all molecules at the site (two-sided binomial p < 0.05) when `SOR` exceeds 2 or one strand holds under half of its expected share |
| `SPANNING_DEL` | Long reads: at least 50% of covering molecules delete the site (`SD`) or are skipped beside an alignment indel while the alternate fraction over all molecules is below 0.05 |
| `READ_END` | SNVs: the alternate bases lie nearer the read ends than the other molecules' bases at the site, of the same amplicons with `--primers` (ENDP at most 0.001 and ENDD below half of ENDB); SNVs with `LINKX` are exempt |
| `STAT_UNRESOLVED` | Conservative statistical bound cannot decide significance |
| `IN_CONTROL` | With `--control`: a control sample also shows the allele and may carry it at a comparable fraction |
| `SHIFTED_ALLELE` | Long reads: an indel within 10 bases of a dominant indel (at least 50% of the reads spanning it) whose share of the reads spanning it is at most a fifth of the dominant's (read alignments over the whole contig), and that is the same event placed a few bases apart (same kind and length, haplotypes at most 2 bases apart) or another length or position of it (its haplotype is fewer edits from the dominant's than from the reference); or a one- or two-base change of a homopolymer run whose molecules mostly have another length, with at most a fifth of that length's `RLAF` |
| `MESSY_LOCUS` | Long reads: at least 65% of covering molecules fit neither the reference nor this allele (`OD`/`DP`) and more than twice as many molecules carry other haplotypes as carry this allele (`OD > 2 * alt`) |
| `SMALL_INDEL_NEEDS_CONTROL` | Long reads: an indel of one or two bases below 40% allele fraction, without `--control` or where the control is too shallow to clear it (`CTRL=unclear`), whose reads are not those of one haplotype (no `HLINK`), not in a clean non-homopolymer context (`IEQ` at least 30, `AF` at least 5%, `OD/DP` at most 0.15, and no >=3-base homopolymer within 2 bases), and, in a homopolymer run, whose run-length estimate does not carry it (`RLAF` under 50% and, in runs of up to six bases, not above `RLMIN`, or `RLLR` under 60) With `--experimental-indel-calibration` and a supported classifier null (at least 100 variance-training coordinates, no common substitution in the event or its 2-base flank), corrected statistical/artefact tests can replace the fixed IEQ cutoff, and the 95% Wilson upper read-sampling bound is compared with the 5% AF floor. The same homopolymer and OD limits remain |

`PASS` means no filter applied. A record can carry several filters; `AS_FILTER` repeats the decision for each alternate allele of the record.

### Header settings

`##source=minorcall-<version>+<commit>` names the build (`-dirty` when it was built from uncommitted changes), and the audit JSON carries the same string as `build`; `minorcall --version` prints it too. Lines of the form `##minorcall_<name>=<value>` record the settings the file was made with: `alpha` (family-wise significance of the error test), `bonferroni_tests` and `indel_bonferroni_tests` (the number of tests the correction used), `min_mapq`, `min_baseq`, `min_depth`, `max_depth` (`depth_capped=true` and `peak_raw_depth` are also written when local depth exceeds `--max-depth`), `min_alt_count`, `min_af` (always present; 0 means no floor) and `min_af_indel` and `profile` (only when set), `strand_alpha`, `strand_test` and `sor_max` (the strand rule), `max_indel_len`, `indel_evidence` (how reads are counted for an indel), `controls` (the number of control BAMs, when given), `filter_policy` (`pass_only`, or `all_candidates` with `--no-default-filter`) and `overlap_policy` (how overlapping mates are counted). `replicates` compares these between its inputs.

### Reading the fields

The run-length rejection threshold (`RLMIN`) uses estimated length-change shares
from reference-length runs outside the tested site's reference-block fold. Each
training subset needs at least 50 background runs for its run-length class;
with fewer, the tail provides no minor-allele clearance. The existing AF floors,
likelihood-ratio requirement and majority-allele escape still apply.

- `PCORR` below `alpha` is what makes an allele pass the error test. `LPERR` is the same tail on a log scale that does not saturate, so use it to rank strong calls that all show `PERR=1e-30`.
- The error test models **sequencing** error only. Amplification and reverse-transcription errors are not in it, which is why calls at 0.5 to 3% can PASS on amplicon data and still be noise (see the validation notes).
- `SOR` is a strand effect size that does not grow with depth; `SBP` is a p-value that does. The `STRAND_BIAS` filter needs both to be extreme.
- With `--primers`, both strand fields and `ENDB`/`ENDP` compare molecules within amplicons (the primer intervals the fragment starts and ends in), so a haplotype that one of two overlapping amplicons does not carry, and that is therefore seen from one side only, is not taken for an artefact. `SBP` is then Fisher's exact test when one amplicon has both reference and alternate molecules, the exact stratified test (sum of the amplicons' hypergeometric counts) with up to 200 alternate molecules, and Cochran-Mantel-Haenszel above; amplicons lacking either kind are left out, unless they hold most of the alternate molecules, when the pooled table decides. `SOR` compares the alternate split with the reference split weighted to the alternate's amplicons. For `ENDP`, each alternate molecule is matched by non-alternate molecules of its amplicon, or of the whole site where that has fewer than 20. Without primers there is one stratum: classes from the alignment itself (which end the base is nearer, whether that end is clipped) passed more errors in pure controls than true variants in mixtures, because a read's clipping follows from its own errors.
- `NFRAG` and `FRAGP`: few distinct fragments with a small `FRAGP` look like duplicates carrying an error. In amplicon libraries many true molecules share coordinates, so low values are normal there. `ENDD` well below `ENDB` with a small `ENDP` means the alternate base sits near read ends where the other reads' bases do not; `READ_END` filters an SNV when `ENDP` is at most 0.001 and `ENDD` is below half of `ENDB`. Both p-values come from 2,000 fixed-seed random draws, so they cannot fall below 0.0005 and do not depend on thread count.
- `LINKX` marks a short-read SNV stopped only by `STRAND_BIAS` and/or `READ_END` (listed in `LINKXF`), with at least 5 molecules and 1%, whose molecules carry another allele nearby: a haplotype's alleles travel on the same molecules, and its reads' geometry is not an artefact. Partners are confident non-reference bases within 250 bases that at least 5 of its molecules carry, with an overall share between half and twice its own. In `POSBASE:a/b:c/d:p`, `a` of the `b` alternate molecules over the partner carry it, `c` of the `d` other molecules do, and `p` is the one-sided Fisher exact p corrected for the partners examined and the genome's SNV tests. It exempts when `p` is below `alpha`, `a/b` is at least 0.5, `c/d` is at most a fifth of `a/b`, and the scarcer strand holds at least a tenth of the alternate molecules the reference split predicts there: a haplotype's geometry thins one strand, while an error of one strand, which recurs with its neighbours on the same reads, all but empties it.
- `HRUN` and `HRUNB` mark indels beside a homopolymer run, where polymerase slippage is common (the report counts PASS indels that are one-base events of the run's own base, in a run of 3 or more, below 3%, in `summary.slippage_like_indels`): for example `bcftools view -e 'INFO/HRUN>=3 && INFO/AF<0.03'`.
- For an indel, `DP` and `AD` come from comparing each read with the sequence the reference predicts and the sequence the allele predicts, not from where the aligner put a gap. A read counts for the allele or against it only if it reaches at least six bases past the point where the two sequences first differ; reads that stop short, or that fit both about equally (inside a long repeat, say), are in `UNDECIDED`, not in `DP`. So an indel's `DP` can be well below the depth of the SNVs beside it, and `REALN` says how many of the alternate molecules the aligner had written some other way (as mismatches, or clipped).
- With `--control`, every allele that passes the other filters carries `CTRL` (`absent`, `present` or `unclear`), and `CDP` and `CAD`: the molecules at the site, and those with the allele, in the control that shows the most of it. `present` alleles are filtered `IN_CONTROL`. `unclear` means the control is too shallow there to say; the allele is kept, except a long-read indel of one or two bases below 40%, which stays `SMALL_INDEL_NEEDS_CONTROL` unless linkage to a haplotype passes it (`HLINK`).
- `RLAF`, `RLLR` and `RLMIN` (long reads, indels of one or two bases of a homopolymer run of 2 to 12 bases): the estimated share of molecules whose run has the allele's length, from the run length every spanning read shows between exactly matching reference bases on either side and the sample's own distribution of shown lengths at runs of that base and length (true lengths up to two bases either side of the reference's, by EM); twice the log-likelihood gain from letting molecules have that length; and the `RLAF` a minor allele needs to pass without a control (0.15 in 2-base runs, 0.05 in 3 to 6-base runs, or 2.5 times the 99th percentile of that length change at reference-length runs of that class, whichever is larger; 0.5 in runs of 7 or more bases). `AF` stays the read comparison's share, so `RLAF` can be far higher for an allele most of whose reads show its run a base short or long. Runs where fewer than 0.6 times the sample's median share of spanning reads show the length cleanly (a substitution in or beside the run) have no estimate.
- `LINK` marks an indel below 10% that failed only the error test and was rescued because its reads also carry a nearby variant of similar fraction.
- `HLINK` marks a long-read indel of one or two bases below 40% that failed only `SMALL_INDEL_NEEDS_CONTROL` and passed because the reads carrying it are those of one haplotype. Partners are the substitutions in at least 3 reads and 1% at their position, and the other candidate indels, 20 bases or more from the indel and on the reads over it; each splits the reads into those with its allele (a base; an indel, `+`/`-` and its bases; or `~` and an indel for the reads without it, the reference side of a haplotype) and the rest at that position. In `PARTNER:a/b:c/d:r:p`, `PARTNER` is the one-based position followed by that allele, `a` of the `b` reads with the allele carry the indel, `c` of the `d` other reads carry it and `r` of those fit the reference at the indel, and `p` is the one-sided Fisher exact p corrected for the partner splits examined and for the candidate indels of one or two bases in the genome. It passes when `p` is below `alpha`, `a/b` is at least half of `r/d` (a read fits its own haplotype's allele about as often as the other reads fit the reference, so a real indel gives nearly the same share and an error only its own rate) and `c/d` is at most a fifth of `a/b`. A substitution within 3 bases of the indel's homopolymer run changes that run on its haplotype, and with it the error rate: such positions are never partners, and if one of them is linked to the indel (uncorrected p < 0.001) `a/b` must reach 0.8 of `r/d`. An indel that is the only difference of its haplotype over more than a read length has no partner and stays filtered.

## `minorcall annotate`

Adds three INFO fields to the records it reads.

| ID | Number | Type | Meaning |
|---|---|---|---|
| `MCSQ` | . | String | Amino-acid consequence of each alternate allele for each overlapping transcript, alone against the reference. Format: allele\|consequence\|gene\|protein\|strand\|aa_change\|cds_change\|codon_change\|peptide\|shared_codon\|obs_n\|obs_residues. shared_codon lists other PASS alleles that change the same residue. obs_n and obs_residues (with --bam, substitutions only) are the molecules that show the whole codon and the residues they encode as residue:molecules joined by &, which gives the joint effect of alleles carried together |
| `MCDENS` | 1 | Integer | Other PASS alleles within 50 bases. Descriptive: on CleanPlex amplicon data it did not separate real variants from errors |
| `MCCLUSTER` | 0 | Flag | At least 1 other PASS alleles within 50 bases |

`MCSQ` has one entry per alternate allele and transcript, entries separated by commas and columns by `|`:

| Column | Meaning |
|---|---|
| 1 `allele` | Index of the alternate allele in the record (1-based). |
| 2 `consequence` | `synonymous_variant`, `missense_variant`, `stop_gained`, `stop_lost`, `start_lost`, `frameshift_variant`, `inframe_insertion` or `inframe_deletion`. Non-coding alleles get no entry. |
| 3 `gene`, 4 `protein` | Gene name and protein ID from the GFF3. Entries that differ only in the protein (ORF1a and ORF1ab) are merged, with the proteins joined by `/`. |
| 5 `strand` | `+` or `-`. |
| 6 `aa_change` | One-letter change with 1-based protein position, for example `D614G`; `Y1425=` for synonymous, `Q57*` for a stop gained, `L2146fs` for a frameshift, `E156_R158del` or `E156_R157insXYZ` for in-frame events. Several residues joined by `+` when one allele changes more than one. |
| 7 `cds_change` | Coding-sequence change on the transcript strand, for example `c.2789A>C`. |
| 8 `codon_change` | Reference and alternate codon for a substitution, for example `GAT>GCT`; `.` otherwise. |
| 9 `peptide` | Mature-peptide name from the GFF3 (for example `nsp12`, or `nsp12:P323L` for a substitution); `.` if none. |
| 10 `shared_codon` | Other PASS alleles that change the same residue, `&`-separated, or `.`. Each allele is annotated alone, so their combined effect depends on phase. |
| 11 `obs_n`, 12 `obs_residues` | With `--bam`, for substitutions: the molecules that show the whole codon, and the residues they encode as `residue:molecules` joined by `&`. This is the joint effect of alleles carried together, read from the data. |

`MCDENS` is descriptive. `MCCLUSTER` is set only if `--cluster-min` is given; no threshold is recommended.

`--codon-table` writes one row per observed codon at each codon a PASS substitution touches: `gene`, `protein`, `strand`, `aa_position`, `ref_codon`, `ref_residue`, `observed_codon`, `observed_residue`, `molecules`, `informative_molecules`, `fraction`, `pass_alleles_in_codon`.

`--haplotype-effects` writes one row per haplotype and transcript: `block`, `haplotype`, `pattern`, `frequency`, `molecules`, `informative_molecules`, `alleles`, `gene`, `protein`, `consequence`, `aa_change`, `cds_change`, `alone` (what each allele does by itself) and `differs` (`yes` when carrying the alleles together changes the outcome, for example compensating frameshifts or two substitutions in one codon).

## `minorcall haplotype`

A tab-separated table, one row per haplotype in each block:

| Column | Meaning |
|---|---|
| `block` | Block number. Blocks overlap and are not joined. |
| `contig`, `first_pos`, `last_pos` | Span of the block (1-based). |
| `n_sites`, `sites` | Number of alleles and their `pos:REF>ALT` list. |
| `haplotype` | `H1`, `H2`, ... by decreasing frequency, or `other` for patterns below `--min-haplotype-molecules` and `--min-haplotype-fraction` pooled together. |
| `pattern` | One character per allele in `sites`: `1` carries the alternate allele, `0` the reference. |
| `molecules`, `informative_molecules` | Molecules showing this pattern, and molecules that cover every allele of the block (the denominator). |
| `frequency`, `ci_low`, `ci_high` | `molecules / informative_molecules` and its 95% Wilson interval. |

`00000` means none of the called alleles, not the reference strain. Blocks supported by few molecules have wide intervals.

## `minorcall reconstruct`

Writes a primary haplotype table with the same columns as `minorcall haplotype` (without an `other` pooled row; `ci_low` and `ci_high` are 95% intervals from a Poisson bootstrap over molecules, and on long reads `frequency` weights each molecule by its informed sites). On long reads, multi-allelic SNVs sharing a reference position are constrained to at most one active alternate allele per haplotype; one-base indels and noisy or homopolymer two-base indels are excluded from phasing (while remaining in consensus FASTA output), whereas sample-clean two-base non-homopolymer indels (`INFO/IEQ` at least 25, `INFO/OD/INFO/DP` at most 0.15, `INFO/HRUN` at most 2) are phased; and alleles within 10 bp of a base that at least 25% of covering reads delete are left out (a PASS deletion of 3 bp or more, or a clean two-base deletion, with no other indel allele within that window is kept). Skipped unsupported, conflicting or masked alleles are reported in the stderr summary.

Long-read admission retains the ordinary support route (by default at least five expected molecules and 0.25% model frequency). A well-separated haplotype with multiple private alleles can alternatively use the lower-frequency route (by default at least ten expected molecules and a floor of 0.02%). Eligibility for that exception never raises the ordinary molecule requirement. These checks use molecule responsibilities and coverage-adjusted support, before the site weighting used for reported frequencies; likelihood, near-copy and chimera safeguards still apply.

With `--fasta PATH`, writes reconstructed haplotype sequences in FASTA format (80 bases per line). The default is `--fasta-mode sites` on short reads and `--fasta-mode consensus` on long reads. `sites` splices each haplotype's called alternate SNVs, deletions, and insertions into the reference slice covering its block (`[first_pos, last_pos]`). Its record header has the form:

`>b{block}_H{rank} contig={contig} span={first}..{last} frequency={freq} ci={lo}..{hi} molecules={mol} informative_molecules={inf} n_sites={n_sites}`

`consensus` uses every read assigned to each haplotype in that block (all assignment rows, not only primary ones), extends while depth is at least five, calls an unlisted difference when at least 80% of reads agree, and uses `N` for weak or missing support. Its header also includes `sites_span`, `assigned_reads`, `median_depth`, `n_ambig`, `uncalled_diffs`, and `conflicts`.

On long reads, uncertain homopolymer runs of 2–6 reference bases can also be resolved with the sample's run-length model. Kernels are fitted outside each run's reference block in an additional BAM pass, and the assigned reads are measured with the same exact-flank and primer/junction rules. The initial measurability and outlier selection use sample-wide summaries, so this is not a fully nested holdout of every fitting decision. A correction changes at most two bases, requires twice the log-likelihood margin over every competing length to be at least 60, and must account for at least 80% of the molecules in the run-length mixture fit. Strong direct agreement (80%), low depth or measurability, nearby phased alleles and supported competing complex events prevent correction. This affects only the exported consensus sequence; haplotype inference, frequencies, read assignments and VCF calls are unchanged. The likelihood margin does not account for all uncertainty in the fitted kernels.

With `--read-assignments PATH`, writes a tab-separated table with one row per molecule and block where the molecule has at least one informative site. Rows are grouped by block, in BAM order within a block. Exactly one row per molecule has `primary` = `1`; the stderr counts of assigned and unassigned reads count molecules by their primary row:

| Column | Meaning |
|---|---|
| `read` | Read name (`qname`; paired mates are combined per molecule). |
| `contig` | Reference contig name. |
| `block` | 1-based block number matching the haplotype table. |
| `haplotype` | Assigned haplotype (`H1`, `H2`, ... by decreasing frequency) or `unassigned`. |
| `assignment` | Combined identifier `b{block}/H{rank}` when assigned, or `unassigned`. A molecule is assigned when the best haplotype has posterior at least `0.80`, margin at least `0.20` over the runner-up or the “none of these” outcome, strictly higher likelihood than the runner-up haplotype, and mismatches at no more than 20% of informative sites. A non-primary row whose haplotype differs from the primary row's haplotype at more than 20% of the alleles both blocks hold is `unassigned` (one molecule cannot carry both; this is typically a close relative matching a block's only haplotype at the few alleles it informs). |
| `posterior` | Probability of the best block haplotype under the fitted model and `--error-rate`, including a 1% prior for “none of these” with independent 50:50 states at informative sites. |
| `margin` | Difference between the best haplotype posterior and the larger of the runner-up or “none of these” posterior. |
| `informative_sites` | Number of block alleles where the molecule has an unambiguous `REF` or `ALT` state. |
| `mismatches` | Number of mismatches between the molecule's informative states and the top haplotype. |
| `primary` | `1` on one row per molecule: the assigned row with the most informative sites (ties: larger `margin`, then the earlier block), or the row with the most informative sites when the molecule is assigned in no block (same ties); `0` otherwise. Use `primary` = `1` for one call per read. |

## `minorcall replicates`

| ID | Number | Type | Meaning |
|---|---|---|---|
| `NREP` | 1 | Integer | Replicates in which the allele PASSes |
| `NSEEN` | 1 | Integer | Replicates with any record for the allele; counts filtered candidates only for inputs made with --no-default-filter |
| `DP` | 1 | Integer | Usable molecule depth summed over replicates with a record |
| `AD` | R | Integer | Reference then alternate molecule depths summed over replicates with a record |
| `AF` | A | Float | Pooled alternate fraction over replicates with a record |
| `PCORR` | A | Float | Largest Bonferroni-corrected error-test probability among the PASS replicates (the weakest evidence) |
| `REPHET` | 1 | Float | Smallest pairwise Fisher p-value of the allele-fraction difference between replicates, times the number of pairs. Informational; not used to filter, because template sampling makes true variants disagree |

The `FORMAT` fields `DP`, `AD`, `AF` and `FT` give each replicate's own depth, counts, fraction and filter (`.` where the replicate has no record). `REPLICATE_SUPPORT` marks alleles that PASS in fewer replicates than `--min-replicates`.

For technical replicates only; see the README.

## `minorcall consensus`

Writes an 80-column wrapped consensus FASTA built from called variants (`PASS` records by default unless `--include-filtered`). Sequence names keep the reference FASTA contig IDs unless `--name` (single-contig override) or `--prefix` is set.

- **Variant selection.** SNVs (and length-preserving MNVs) apply when their allele fraction meets `--min-af` (default `0.5`), and indels apply when their fraction meets `--indel-min-af` (defaults to `--min-af`, skipped with `--no-indels`). Allele fraction is read from `INFO/AFALL` on SNVs with spanning deletions when present, otherwise `INFO/AF`, `FORMAT/AF`, `FORMAT/GT`, or `1.0` for bare VCFs.
- **Masking and IUPAC ambiguity.** With `--bam`, positions whose usable molecule depth is below `--min-depth` (default `10`, counting high-depth deletions toward depth) are masked alongside any `--mask` BED intervals using `--mask-char` (`N`, `-`, or `lower`). With `--iupac-min-af`, unmasked SNV positions where at least two alleles reach the threshold receive the matching IUPAC code; `--ambiguous-indel` controls whether indels between `--iupac-min-af` and `--indel-min-af` are kept as reference (`skip`) or masked (`mask`). `--trim-ns` strips leading and trailing `N`/`-` bases from each contig.
- **Liftover chain (`--chain`).** Optional UCSC chain file mapping reference coordinates to consensus coordinates (including clipped starts when `--trim-ns` is set).
- **Stderr summary.** Unless `-q` is given, reports contigs, total reference/output bases, covered bases and median depth (when `--bam` is provided), applied SNVs/indels/MNVs, IUPAC/masked/trimmed bases, resolved conflicts, unsupported records, and any uncalled major-difference warnings.

## Audit JSON

`platform.provenance.basecall_model` preserves a full basecaller model identifier
(for example, `dna_r10.4.1_e8.2_400bps_sup@v5.0.0`) with its source. This retains
configuration details beyond the separate chemistry, accuracy and version fields
for both R9 and R10. An accuracy-only selector such as `sup` leaves the full model
unknown; distinct identifiers are reported as conflicting. This metadata changes
no calling thresholds.

The audit file written by `call` records the settings, test counts, candidate and PASS counts, excluded observations, the fitted error models (including `summary.snv_context.block_bp`, the cross-fitting block size up to 1,000 bp scaled down on short targets), optional `summary.depth_capping` (`cap`, `peak_raw_depth`, `capped_bins` when local depth exceeds `--max-depth`), and `significant_calls_by_af` (alleles that pass every filter except `LOW_AF`, by allele-fraction band and per 10 kb). It is meant for reading by people and scripts that need to know how a VCF was made; its keys can change between versions. `platform` holds the platform taken (`illumina`, `nanopore`, `hifi`, or `unknown` when only read length or indel rate decided), `reads` (`short` or `long`), the `evidence` that decided, `indels_per_kb` (counting only indel alleles in under half of the spanning reads), `median_aligned_length` and `sampled_reads`, and `provenance`: `chemistry` (`R9.4.1`, `R10.4.1`), `pore_speed` (`260 bps`, `400 bps`), `basecaller` (with version), `model_accuracy` (`fast`, `hac`, `sup`), `model_version` and `aligner` (with version and preset), each as `{value, source}` read from `@RG` `DS`/`PM`, `@PG` (`ID`, `VN`, `CL`) and, when present, `basecall_model_version_id=` in read names. A field is `unknown` without evidence and `conflicting (A vs B)` when sources disagree. It is recorded and printed for long reads only and changes no call. `base_qualities` is `{"kind": "informative"}`, `{"kind": "constant", "value": Q}` (99% of sampled bases share one value; `call` then rebuilt the qualities from the alignment) or `{"kind": "missing"}`. `summary.sensitivity` holds the SNV detection-limit estimate shown in the report: `median_depth`, `error_test_molecules` and `error_test_limit` (alternate molecules the error test needs at the median depth, and that as a fraction), `min_alt_count_limit`, `effective_limit` and `binding` (what sets it: `error test`, `--min-alt-count` or `--min-af`), `detectable_1pct` and `detectable_5pct` (the fraction of callable bases where a true allele at that fraction has at least an 80% chance of enough alternate molecules to pass the error test and the filters), `below_min_depth` and `per_alt_error_rate`. It models sequencing error only and is an optimistic bound.

In `summary.snv_context_model`, `dispersion_censor_multiplier` records the
high-depth training-count censor: 8 for identified Nanopore data (R9 and R10),
2 for Illumina, HiFi, CLR and unknown platforms. This controls the dispersion
fit's treatment of large residuals; it is not an allele-fraction floor. The
same value is recorded in settings and the VCF header. Generic long-read
detection alone does not imply Nanopore; use `--platform ont` when that is known.

In that summary, `dispersion` is a single pooled estimate from
residuals against cross-fitted base/context means. `dispersion_sites` counts
site/alternate residual records, not distinct physical positions. The base
rates and context coefficients withhold the tested block's fold; the pooled
SNV dispersion and the choice of context factors do not form a fully nested
fit. This differs from the classified indel mean/variance holdouts below.

The CIGAR indel model withholds the tested reference fold from its mean.
Its insertion/deletion `dispersion` summaries pool residuals over all folds;
that variance is used for short reads and long-read CIGAR fallbacks. Thus
`CIGAR_CF` does not imply a fold-withheld variance. Counts behind these fits
are site/class records, rather than unique physical coordinates.

`settings.experimental_indel_calibration` records the explicit opt-in.
The additional classifier-training pass is skipped by default.

With `--experimental-indel-calibration` on long reads,
`summary.indel_model.classified` records the exact-allele null:
its sampler, selected `(BAM contig ID, zero-based interbase coordinate)` pairs,
hypothesis and excluded-site counts, and each fold/kind/cell's mean, cautious
upper rate, dispersion, variance-site count and clean-gate coverage. The existing
`insertion`/`deletion` summaries describe the retained CIGAR model. Missing
classified cells, or insufficient independent background for a kind, retain
both CIGAR parameters; `INULL` identifies the source actually tested. This fit
uses all outcomes, including zero ALT, at a bounded 256 reference-only sites;
alternate strings do not count as independent physical sites. Mean residuals
for variance withhold both the tested fold and each residual's fold. Existing
sample-trained mismatch caps and candidate/combination pools are retained, so
this is not a fully nested fit of every nuisance estimate.

The supported clean-context path keeps observed `AF` unchanged. Its Wilson
bound accounts for finite read sampling around the reporting floor; it does
not establish a biological detection limit or a lower bound of 5% on accepted
alleles. PCR dependence is not modelled by that interval. Homopolymer and
variable-template contexts retain their existing safeguards; their misses are
caller limitations, not automatic exclusions from benchmark callability.
