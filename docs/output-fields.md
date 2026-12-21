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
| `SBP` | A | Float | Two-sided strand-bias p-value against the reference (SNVs) or other (indels) molecules seen on one strand; with `--primers`, stratified by amplicon (see below) |
| `SAF` | A | Integer | Forward-strand alternate molecule count; a molecule whose overlapping mates agree counts on both strands |
| `SAR` | A | Integer | Reverse-strand alternate molecule count; a molecule whose overlapping mates agree counts on both strands |
| `MPA` | A | Integer | Alternate molecules whose overlapping mates agree on opposite strands |
| `MPD` | A | Integer | Molecules whose overlapping mates disagree on opposite strands, one mate showing the alternate |
| `SOR` | A | Float | GATK strand odds ratio of the alternate against the other molecules seen on one strand (standardised to the alternate molecules' amplicons with `--primers`); large values mean a strong strand imbalance regardless of depth |
| `LINKX` | 1 | String | SNVs passed by linkage despite the filters in `LINKXF`, as `POSBASE:a/b:c/d:p` (see below) |
| `LINKXF` | 1 | String | The filters `LINKX` lifted, joined with ampersands |

**Mean qualities of the alternate molecules**

| ID | Number | Type | Meaning |
|---|---|---|---|
| `MBQ` | A | Float | Mean alternate base-call Phred quality |
| `MMQ` | A | Float | Mean alternate mapping Phred quality |
| `MAQ` | A | Float | Mean alternate alignment-contribution Phred quality |
| `IEQ` | A | Float | Indels: Phred of the sample's error rate for this class of event (kind, length, and homopolymer or tandem context), fitted on other reference blocks |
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
| `HLINK` | 1 | String | Long reads: an indel of one or two bases below the small-indel floor (40%; 30% on R10 outside homopolymers; 30% on PacBio HiFi, 20% outside homopolymers) passed by linkage to a haplotype instead of a control, as `PARTNER:a/b:c/d:r:p` (see below) |
| `RLAF` | 1 | Float | Long reads, an indel of one or two bases of a homopolymer run: estimated share of molecules whose run has the allele's length, from the run length every read spanning the run shows and the sample's own distribution of the lengths reads show at runs of that base and length |
| `RLLR` | 1 | Float | Long reads: twice the log-likelihood gain of the run-length estimate from allowing molecules with the allele's length |
| `RLMIN` | 1 | Float | Long reads: the `RLAF` a minor allele needs to pass without a control (0.15 in 2-base runs, 0.05 in 3–6-base runs, or 2.5 times the 99th percentile at reference-length runs of that class, whichever is larger; 0.5 in longer runs) |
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
| `STRAND_BIAS` | Strand imbalance (within amplicons, with `--primers`): `SBP` below strand alpha and, unless the strand test is fisher, `SOR` above sor_max, unless the overlapping mates confirm the allele; or overlapping mates that mostly disagree (`MPD` at least 3 and above `MPA`); SNVs with `LINKX` are exempt. Long reads also: forward/reverse split departing from the strand ratio of all molecules at the site (two-sided binomial p < 0.05) when `SOR` exceeds 2 or one strand holds under half of its expected share |
| `SPANNING_DEL` | Short reads: at least 50% of covering molecules delete the site (`SD`) while the alternate fraction over all molecules (`AFALL`) is below 0.05. Long reads: at least 50% of covering molecules delete the site or are skipped beside an alignment indel while `AFALL` is below 0.05, or the substitution matches the shifted boundary base of a common short indel (`<= 3 bp`, `AF >= 12%`) at `<= 45%` of its fraction |
| `READ_END` | SNVs: the alternate bases lie nearer the read ends than the other molecules' bases at the site, of the same amplicons with `--primers` (ENDP at most 0.001 and ENDD below half of ENDB); SNVs with `LINKX` are exempt |
| `STAT_UNRESOLVED` | Conservative statistical bound cannot decide significance |
| `IN_CONTROL` | With `--control`: a control sample also shows the allele and may carry it at a comparable fraction |
| `SHIFTED_ALLELE` | Long reads: an indel within 10 bases of a dominant indel (at least 50% of the reads spanning it) whose share of the reads spanning it is at most a fifth of the dominant's (read alignments over the whole contig), and that is the same event placed a few bases apart (same kind and length, haplotypes at most 2 bases apart) or another length or position of it (its haplotype is fewer edits from the dominant's than from the reference); or a one- or two-base change of a homopolymer run whose molecules mostly have another length, with at most a fifth of that length's `RLAF` |
| `MESSY_LOCUS` | Long reads: at least 65% of covering molecules fit neither the reference nor this allele (`OD`/`DP`) and more than twice as many molecules carry other haplotypes as carry this allele (`OD > 2 * alt`) |
| `SMALL_INDEL_NEEDS_CONTROL` | Long reads: an indel of one or two bases below 40% allele fraction (30% on R10 chemistry when no homopolymer of three or more bases lies within two bases; on PacBio HiFi 30%, and 20% with no such homopolymer; PacBio reads with 5 or more indels per kb, legacy CCS or CLR, keep 40%), not judged by the run-length estimate (on R10, in a run of 7 to 12 bases, at least 40% of the molecules at its length with `RLLR` at least 10 passes this filter and the error test), without `--control` or where the control is too shallow to clear it (`CTRL=unclear`), whose reads are not those of one haplotype (no `HLINK`), not in a clean non-homopolymer context (`IEQ` at least 30, `AF` at least 5%, `OD/DP` at most 0.15, and no >=3-base homopolymer within 2 bases; on R10 only `OD/DP` and the homopolymer test apply), and, in a homopolymer run, whose run-length estimate does not carry it (`RLAF` under 50% and, in runs of up to six bases, not above `RLMIN`, or `RLLR` under 60). |

`PASS` means no filter applied. A record can carry several filters; `AS_FILTER` repeats the decision for each alternate allele of the record.

### Header settings

Long-read VCFs record whether primer stratification was requested in `##minorcall_primer_strata`. The standalone validator uses this setting to check strand filters against the evidence available in INFO. Earlier files without the setting and stratified calls do not expose all the strand counts needed for this check.

`##source=minorcall-<version>+<commit>` names the build (`-dirty` when it was built from uncommitted changes), and the audit JSON carries the same string as `build`; `minorcall --version` prints it too. Lines of the form `##minorcall_<name>=<value>` record the settings the file was made with: `alpha` (family-wise significance of the error test), `bonferroni_tests` and `indel_bonferroni_tests` (the number of tests the correction used), `min_mapq`, `min_baseq`, `min_depth`, `max_depth` (`depth_capped=true` and `peak_raw_depth` are also written when local depth exceeds `--max-depth`), `snv_train_depth` (the depth the substitution model learns from; 0 means every read the calls use), `min_alt_count`, `min_af` (always present; 0 means no floor) and `min_af_indel` (only when set), `strand_alpha`, `strand_test` and `sor_max` (the strand rule), `max_indel_len`, `indel_evidence` (how reads are counted for an indel), `controls` (the number of control BAMs, when given), `filter_policy` (`pass_only`, or `all_candidates` with `--keep-filtered`) and `overlap_policy` (how overlapping mates are counted). `replicates` compares these between its inputs.

### Reading the fields

The run-length rejection threshold (`RLMIN`) uses estimated length-change shares
from reference-length runs outside the tested site's reference-block fold. Each
training subset needs at least 50 background runs for its run-length class;
with fewer, the tail provides no minor-allele clearance. The AF floors,
likelihood-ratio requirement and majority-allele escape also apply.

- `PCORR` below `alpha` is what makes an allele pass the error test. `LPERR` is the same tail on a log scale that does not saturate, so use it to rank strong calls that all show `PERR=1e-30`.
- The error test models **sequencing** error only. Amplification and reverse-transcription errors are not in it, which is why calls at 0.5 to 3% can PASS on amplicon data and still be noise.
- `SOR` is a strand effect size that does not grow with depth; `SBP` is a p-value that does. The `STRAND_BIAS` filter needs both to be extreme.
- A molecule whose two mates both cover the site on opposite strands was seen twice. When they agree it counts in `SAF` and in `SAR` and in `MPA`; when they disagree it is dropped from the counts and, if one mate shows the alternate, counted in `MPD`. `SBP`/`SOR` test only the molecules seen on one strand. An error of one strand makes overlapping mates disagree, so it shows as `MPD` with almost no `MPA`, whatever the fragment lengths: at least 3 `MPD` and more than `MPA` is `STRAND_BIAS`. Conversely, an allele with at least 3 `MPA`, more than `MPD`, seen on both strands at least half as often as the other molecules of its amplicons, is real for the most part, and a strand imbalance of its one-strand molecules (reads of one direction mapping worse across a cluster of differences, say) does not make it `STRAND_BIAS`.
- With `--primers`, both strand fields and `ENDB`/`ENDP` compare molecules within amplicons (the primer intervals the fragment starts and ends in; the fragment runs from one mate's first sequenced base to the other's, clipped bases included, so primers clipped after alignment place it the same), so a haplotype that one of two overlapping amplicons does not carry, and that is therefore seen from one side only, is not taken for an artefact. `SBP` is then Fisher's exact test when one amplicon has both reference and alternate molecules, the exact stratified test (sum of the amplicons' hypergeometric counts) with up to 200 alternate molecules, and Cochran-Mantel-Haenszel above; amplicons lacking either kind are left out, unless they hold most of the alternate molecules, when the pooled table decides. `SOR` compares the alternate split with the reference split weighted to the alternate's amplicons. For `ENDP`, each alternate molecule is matched by non-alternate molecules of its amplicon, or of the whole site where that has fewer than 20. Without primers there is one stratum: classes from the alignment itself (which end the base is nearer, whether that end is clipped) passed more errors in pure controls than true variants in mixtures, because a read's clipping follows from its own errors.
- `NFRAG` and `FRAGP`: few distinct fragments with a small `FRAGP` look like duplicates carrying an error. In amplicon libraries many true molecules share coordinates, so low values are normal there. `ENDD` well below `ENDB` with a small `ENDP` means the alternate base sits near read ends where the other reads' bases do not; `READ_END` filters an SNV when `ENDP` is at most 0.001 and `ENDD` is below half of `ENDB`. Both p-values come from 2,000 fixed-seed random draws, so they cannot fall below 0.0005 and do not depend on thread count.
- `LINKX` marks a short-read SNV stopped only by `STRAND_BIAS` and/or `READ_END` (listed in `LINKXF`), with at least 5 molecules and 1%, whose molecules carry another allele nearby: a haplotype's alleles travel on the same molecules, and its reads' geometry is not an artefact. Partners are confident non-reference bases within 250 bases that at least 5 of its molecules carry, with an overall share between half and twice its own. In `POSBASE:a/b:c/d:p`, `a` of the `b` alternate molecules over the partner carry it, `c` of the `d` other molecules do, and `p` is the one-sided Fisher exact p corrected for the partners examined and the genome's SNV tests. It exempts when `p` is below `alpha`, `a/b` is at least 0.5, `c/d` is at most a fifth of `a/b`, and the scarcer strand holds at least a tenth of the alternate molecules the reference split predicts there: a haplotype's geometry thins one strand, while an error of one strand, which recurs with its neighbours on the same reads, all but empties it. It does not lift `READ_END` when at least half of the alternate molecules are agreeing overlapping mates with the allele near the ends of both (within half of `ENDB`): that is the end of the fragment, which both mates copy, and a haplotype's geometry does not explain it.
- Below 1%, `LINKX` also passes an SNV that only `ERROR_TEST` stops (short reads without `--primers`, HiFi and CLR; not Nanopore), when the error test without the sample's learned site-level excess already rejects it and at least two partners, 20 bases or more apart, pass the test above. A strain below 1% that differs at many sites is part of the model's training and can be learned as that excess; its alleles travel together, and errors do not. One linked pair is not enough: an early amplification error copied with its neighbour, or one misaligned stretch, links two alleles once. Linkage shows the alleles come from a real template, not that the template belongs to the sample: carry-over from another sample passes too.
- `HRUN` and `HRUNB` mark indels beside a homopolymer run, where polymerase slippage is common (the report counts PASS indels that are one-base events of the run's own base, in a run of 3 or more, below 3%, in `summary.slippage_like_indels`): for example `bcftools view -e 'INFO/HRUN>=3 && INFO/AF<0.03'`.
- For an indel, `DP` and `AD` come from comparing each read with the sequence the reference predicts and the sequence the allele predicts, not from where the aligner put a gap. A read counts for the allele or against it only if it reaches at least six bases past the point where the two sequences first differ; reads that stop short, or that fit both about equally (inside a long repeat, say), are in `UNDECIDED`, not in `DP`. So an indel's `DP` can be well below the depth of the SNVs beside it, and `REALN` says how many of the alternate molecules the aligner had written some other way (as mismatches, or clipped).
- With `--control`, every allele that passes the other filters carries `CTRL` (`absent`, `present` or `unclear`), and `CDP` and `CAD`: the molecules at the site, and those with the allele, in the control that shows the most of it. `present` alleles are filtered `IN_CONTROL`. `unclear` means the control is too shallow there to say; the allele is kept, except a long-read indel of one or two bases below 40%, which stays `SMALL_INDEL_NEEDS_CONTROL` unless linkage to a haplotype passes it (`HLINK`).
- `RLAF`, `RLLR` and `RLMIN` (long reads, indels of one or two bases of a homopolymer run of 2 to 12 bases): the estimated share of molecules whose run has the allele's length, from the run length every spanning read shows between exactly matching reference bases on either side and the sample's own distribution of shown lengths at runs of that base and length (true lengths up to two bases either side of the reference's, by EM); twice the log-likelihood gain from letting molecules have that length; and the `RLAF` a minor allele needs to pass without a control (0.15 in 2-base runs, 0.05 in 3 to 6-base runs, or 2.5 times the 99th percentile of that length change at reference-length runs of that class, whichever is larger; 0.5 in runs of 7 or more bases). `AF` stays the read comparison's share, so `RLAF` can be far higher for an allele most of whose reads show its run a base short or long. Runs where fewer than 0.6 times the sample's median share of spanning reads show the length cleanly (a substitution in or beside the run) have no estimate.
- `LINK` marks an indel below 10% that failed only the error test and was rescued because its reads also carry a nearby variant of similar fraction. Short reads with `--primers` (amplicons) never get it.
- `HLINK` marks a long-read indel of one or two bases below the small-indel floor that failed only `SMALL_INDEL_NEEDS_CONTROL` and passed because the reads carrying it are those of one haplotype. Partners are the substitutions in at least 3 reads and 1% at their position, and the other candidate indels, 20 bases or more from the indel and on the reads over it; each splits the reads into those with its allele (a base; an indel, `+`/`-` and its bases; or `~` and an indel for the reads without it, the reference side of a haplotype) and the rest at that position. In `PARTNER:a/b:c/d:r:p`, `PARTNER` is the one-based position followed by that allele, `a` of the `b` reads with the allele carry the indel, `c` of the `d` other reads carry it and `r` of those fit the reference at the indel, and `p` is the one-sided Fisher exact p corrected for the partner splits examined and for the candidate indels of one or two bases in the genome. It passes when `p` is below `alpha`, `a/b` is at least half of `r/d` (a read fits its own haplotype's allele about as often as the other reads fit the reference, so a real indel gives nearly the same share and an error only its own rate) and `c/d` is at most a fifth of `a/b`. A substitution within 3 bases of the indel's homopolymer run changes that run on its haplotype, and with it the error rate: such positions are never partners, and if one of them is linked to the indel (uncorrected p < 0.001) `a/b` must reach 0.8 of `r/d`. An indel that is the only difference of its haplotype over more than a read length has no partner and stays filtered.

## `minorcall annotate`

Adds `MCDENS` and (on coding transcripts) `MCSQ` INFO fields to the records it reads, plus optional `MCCLUSTER` when `--cluster-min` is given.

| ID | Number | Type | Meaning |
|---|---|---|---|
| `MCSQ` | . | String | Amino-acid consequence of each alternate allele for each overlapping transcript, alone against the reference. Format: allele\|consequence\|gene\|protein\|strand\|aa_change\|cds_change\|codon_change\|peptide\|shared_codon\|obs_n\|obs_residues. shared_codon lists other PASS alleles that change the same residue. obs_n and obs_residues (with --bam, substitutions only) are the molecules that show the whole codon and the residues they encode as residue:molecules joined by &, which gives the joint effect of alleles carried together |
| `MCDENS` | 1 | Integer | Other PASS alleles within 50 bases (descriptive; not a standalone error filter) |
| `MCCLUSTER` | 0 | Flag | Optional (`--cluster-min N`, off by default at `0`): at least `N` other PASS alleles within `--cluster-window` bases |

For a complete CDS, the first codon uses the initiation rules for its translation table. Substitutions whose changed codon has an unresolved residue receive no protein prediction. Exported CDS features retain their translation table.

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

A tab-separated table, one row per haplotype in each phase block. A phase block is a stretch of the genome over which molecules link the alleles; molecules do not tell which haplotype of one phase block continues as which in another, so haplotypes are counted and their frequencies given per phase block, not per sample.

| Column | Meaning |
|---|---|
| `block` | Phase block number. Phase blocks overlap and are not joined. |
| `contig`, `first_pos`, `last_pos` | Span of the phase block (1-based). |
| `n_sites`, `sites` | Number of alleles and their `pos:REF>ALT` list. |
| `haplotype` | `H1`, `H2`, ... by decreasing frequency (in the split table of `reconstruct`, the names they have in the unsplit one), or `other` for patterns below `--min-haplotype-molecules` and `--min-haplotype-fraction` pooled together. |
| `pattern` | One character per allele in `sites`: `1` carries the alternate allele, `0` the reference. |
| `molecules`, `informative_molecules` | Molecules showing this pattern, and molecules that cover every allele of the phase block (the denominator). |
| `frequency`, `ci_low`, `ci_high` | `molecules / informative_molecules` and its 95% Wilson interval. |

`00000` means none of the called alleles, not the reference strain. Phase blocks supported by few molecules have wide intervals.

## `minorcall reconstruct`

Writes four files named from `-o` (here `haplotypes.tsv`): the haplotype table and its FASTA as reconstructed, with mosaics marked (`haplotypes.tsv`, `haplotypes.fasta`), and the same with the mosaics split (`haplotypes.split.tsv`, `haplotypes.split.fasta`; see below). `--chimeras flag` or `--chimeras split` writes only one of the two, at `-o`, and `--no-fasta` leaves out the FASTA. The table has the same columns as `minorcall haplotype` (without an `other` pooled row; `ci_low` and `ci_high` are 95% intervals from a Poisson bootstrap over molecules, and on long reads `frequency` weights each molecule by its informed sites). On long reads, multi-allelic SNVs sharing a reference position are constrained to at most one active alternate allele per haplotype; one-base indels and noisy or homopolymer two-base indels are excluded from phasing (while remaining in consensus FASTA output), whereas sample-clean two-base non-homopolymer indels (`INFO/IEQ` at least 25, `INFO/OD/INFO/DP` at most 0.15, `INFO/HRUN` at most 2) are phased; and alleles within 10 bp of a base that at least 25% of covering reads delete are left out (a PASS deletion of 3 bp or more, or a clean two-base deletion, with no other indel allele within that window is kept). Skipped unsupported, conflicting or masked alleles are reported in the stderr summary.

Windows of `--max-span` overlap by half and are joined into longer haplotypes where the major ones can be told apart; a join stops where two major haplotypes agree over a stretch longer than a fragment, and the next phase block starts. A rare haplotype too unlike any of the chain's (a minor strain first found part-way along) is followed across windows as a phase block of its own. Rare haplotypes below 5% that were seen in only one window and not joined are the least reliable output, mostly library errors and recombinants, and are reported only with `--keep-local`.

`--error-rate` (default 0.01) is the chance that a molecule shows the wrong allele at a site it informs, from sequencing and library error together; reported frequencies are corrected for it. The default allows for amplicon and RT-PCR error. An error that recurs on one background, or a haplotype rarer than this rate, cannot be told from an error. For short reads each allele's own rate is also learned from the molecules, and is never lower than this.

Five columns follow `ci_high`. The first four relate each haplotype to the more frequent ones of its phase block; no distance is used as a cut-off, the differences are listed as they are:

| Column | Meaning |
|---|---|
| `parent` | The nearest more frequent haplotype of the phase block that is not a mosaic (fewest differing alleles; the more frequent on a tie); `.` for the most frequent. |
| `parent_alleles` | The alleles by which it differs from `parent`, as `pos:FROM>TO` (`TO` is this haplotype's allele). |
| `clade_frequency` | Its `frequency` plus that of every haplotype placed below it (each row sits below its `parent`). A mosaic's share is not passed up. |
| `mosaic` | For a mosaic, the more frequent haplotypes it copies from 5' to 3' and the called positions each switch falls between, e.g. `H1/H2/H1:2272-2278,6364-6412` (`H1` up to 2272, a switch between 2272 and 2278, `H2` up to 6364, `H1` from 6412); `.` otherwise. A haplotype is a mosaic when copying more frequent haplotypes that are not mosaics themselves explains it with at least one switch, at most one other differing allele, and fewer events (switches plus differences) than its differences from `parent`. |
| `absorbed` | In the split table, the mosaics split into this haplotype and the frequency each gave, e.g. `H6:0.020370,H8:0.012686`; its `frequency` is its frequency in the unsplit table plus these. `.` when none, and always in the unsplit table. |

The unsplit table reports mosaics, marked in `mosaic`. The split table drops them and returns each one's `frequency`, `ci_low` and `ci_high` to the haplotypes it copies, each by the stretch of the block it gives the mosaic (cut midway between the positions a switch falls between); rows are then re-sorted by the new frequencies, and this repeats until no row is a mosaic (a haplotype that gains molecules can overtake one that then reads as a mosaic of it). Every haplotype keeps its name from the unsplit table, in the table, the FASTA and the read assignments, so the two can be compared row by row; the split names then skip the mosaics and need not follow frequency order. Reads are assigned once, to the haplotypes of the unsplit table, so a read that fits a mosaic stays on it, under the mosaic's name and with its pieces in the `mosaic` column of the read assignments. In the split consensus FASTA each haplotype is built from its own reads and, for each mosaic split into it, from the stretch of the mosaic's reads it gave: up to the last called position before a switch and from the first after it (`mosaic_reads=` in the header counts those reads). One pass over the reads builds both FASTAs. `absorbed` lists what each haplotype received; a mosaic found in a later round passes on everything it holds, including what it had received. `parent`, `parent_alleles` and `clade_frequency` refer to the rows that remain. The summary gives the haplotypes of each table and the mosaics. `scripts/plot_mosaic.py haplotypes.tsv H15` draws a mosaic of the unsplit table against the haplotypes it copies (SVG): at each site where they differ, which one it matches, and the stretch taken from each.

There is no limit on the number of haplotypes unless `--max-haplotypes-per-block` sets one for each phase block (there is no limit across phase blocks; where one phase block covers the genome, it is the limit for the sample). The summary gives the haplotypes per phase block, and says when the search for haplotypes in a window reaches the limit (even where the phase block ends up holding fewer, once similar haplotypes are merged), because the reads of further haplotypes then count towards those reported.

Long-read admission has an ordinary support route (by default at least five expected molecules and 0.25% model frequency). A well-separated haplotype with multiple private alleles can alternatively use the lower-frequency route (by default at least ten expected molecules and a floor of 0.02%). Eligibility for that exception never raises the ordinary molecule requirement. These checks use molecule responsibilities and coverage-adjusted support, before the site weighting used for reported frequencies; likelihood, near-copy and chimera safeguards still apply. The near-copy safeguard requires a haplotype fewer than three independent events from another to hold at least 2% of the molecules; differing sites within 10 bp of each other count as one event, up to 50 bp per event, so a misalignment counts once and a long run of dense differences counts as several.

The FASTA holds the reconstructed haplotype sequences (80 bases per line). The default is `--fasta-mode sites` on short reads and `--fasta-mode consensus` on long reads. `sites` splices each haplotype's called alternate SNVs, deletions, and insertions into the reference slice covering its phase block (`[first_pos, last_pos]`). Its record header has the form:

`>b{block}_H{rank} contig={contig} span={first}..{last} frequency={freq} ci={lo}..{hi} molecules={mol} informative_molecules={inf} n_sites={n_sites}`

`consensus` uses molecules directly assigned to that haplotype whose primary assignment does not contradict it, plus unassigned alike reads that do not contradict the primary assignment and (on long reads) share at least one matching phased allele with the haplotype. The record covers the stretch those reads cover at depth five or more, from the first to the last such position (extended beyond the haplotype's sites while depth holds), so it can be shorter than `sites_span`; called alleles outside it are in the table (haplotypes with no position reaching depth five are omitted from the consensus FASTA). Inside it, a difference the model did not phase is written when at least 80% of the reads agree, and `N` marks weak or missing support. An insertion counts on a read when its bases' mean quality reaches the base-quality minimum; where the reads write one insertion differently (no single sequence reaches 80% but all insertions there together do), the most common length's base-by-base majority is written. On long reads, a PASS indel of one or two bases left out of phasing is written on a haplotype when at least five of its reads over it show it and either its share reaches 80% or its share is at least 50% and at least one other haplotype row on the contig (in the same block or another, with depth five or more over the indel) shows it at 0.4 or more below that share; long reads understate indels in homopolymer runs, so a share below 80% is weighed against another haplotype rather than read alone. Reads can supply a deletion over called substitutions, and an indel the model phased as absent; a called indel the model phased as present stays. At a called site the haplotype's modelled allele is written unless at least 80% of its reads agree on another base, which is then written instead (an allele its reads carry may not be among the called alleles, so the modelled state there came from a relative). Its header also includes `sites_span`, `assigned_reads`, `median_depth`, `n_ambig`, `uncalled_diffs` (written differences from the modelled alleles and the reference) and `conflicts` (called sites or deletions where the reads disagree with the modelled state, including called sites a read-supported deletion removes). Contigs with no phased block (clonal samples or contigs without passing phasing sites) still emit a single clonal FASTA record (`frequency=1.000000`, `sites_span=0..0`, `n_sites=0`, numbered after the phased blocks) in both `--fasta-mode consensus` and `--fasta-mode sites`, provided at least one position reaches depth five.

On long reads, uncertain homopolymer runs of 2–6 reference bases can also be resolved with the sample's run-length model. Kernels are fitted outside each run's reference block in an additional BAM pass, and the assigned reads are measured with the same exact-flank and primer/junction rules. The initial measurability and outlier selection use sample-wide summaries, so this is not a fully nested holdout of every fitting decision. A correction changes at most two bases, requires twice the log-likelihood margin over every competing length to be at least 60, and must account for at least 80% of the molecules in the run-length mixture fit. Where at least 80% of the measured reads show one length, that length is taken as it is (the reads that show a run's length exactly agree more than the whole pileup, whose reads with errors nearby place the indel elsewhere). Low depth or measurability, a phased allele within two bases that the haplotype carries and supported competing complex events prevent correction. This affects only the exported consensus sequence; haplotype inference, frequencies, read assignments and VCF calls are unchanged. The likelihood margin does not account for all uncertainty in the fitted kernels.

With `--read-assignments PATH`, writes a tab-separated table with one row per molecule and phase block where the molecule has at least one informative site. Rows are grouped by block, in BAM order within a block. Exactly one row per molecule has `primary` = `1`; the stderr counts of assigned and unassigned reads count molecules by their primary row:

| Column | Meaning |
|---|---|
| `read` | Read name (`qname`; paired mates are combined per molecule). |
| `contig` | Reference contig name. |
| `block` | 1-based phase block number matching the haplotype table. |
| `haplotype` | Assigned haplotype (`H1`, `H2`, ... by decreasing frequency) or `unassigned`. |
| `assignment` | Combined identifier `b{block}/H{rank}` when assigned, or `unassigned`. A molecule is assigned when the best haplotype has posterior at least `0.80`, margin at least `0.20` over the runner-up or the “none of these” outcome, strictly higher likelihood than the runner-up haplotype, and mismatches at no more than 20% of informative sites. A non-primary row whose haplotype differs from the primary row's haplotype at more than 20% of the alleles both phase blocks hold is `unassigned` (one molecule cannot carry both; this is typically a close relative matching a block's only haplotype at the few alleles it informs). |
| `posterior` | Probability of the best phase block haplotype under the fitted model and `--error-rate`, including a 1% prior for “none of these” with independent 50:50 states at informative sites. |
| `margin` | Difference between the best haplotype posterior and the larger of the runner-up or “none of these” posterior. |
| `informative_sites` | Number of phase block alleles where the molecule has an unambiguous `REF` or `ALT` state. |
| `mismatches` | Number of mismatches between the molecule's informative states and the top haplotype. |
| `primary` | `1` on one row per molecule: the assigned row with the most informative sites (ties: larger `margin`, then the earlier phase block), or the row with the most informative sites when the molecule is assigned in no block (same ties); `0` otherwise. Use `primary` = `1` for one call per read. |
| `mosaic` | For a molecule assigned to a mosaic, its pieces as in the table at `-o` (`H1/H2:2881-3157`); `.` otherwise. With `--chimeras split` alone, that includes mosaics found only once others were split. The mosaic is not in the split table; its `absorbed` entries there show where its share went. |
| `read_group` | BAM `RG` tag identifying the molecule's read group alongside `read`, or `.` if the read has no `RG` tag. |
| `pos` | 1-based alignment start (`POS`) distinguishing unpaired molecules that share `read` and `read_group`, or `.` for paired reads. Named mates combine by `(read, read_group)`. |
| `molecule` | 32-hex-character internal molecule identifier shared across all blocks for the same molecule, distinguishing anonymous unpaired alignments even at the same start. Anonymous paired alignments use their read group and ordered R1/R2 endpoints. Ambiguous repeated pairs require template names. |

### Which haplotypes are real

Each row is a pattern that enough molecules share. Whether it is a genome of the sample or something made while the library was prepared is a separate question, and the table answers it only in part. Sort the rows by their relation columns first:

| The row | What it is | What else can make it | How to check |
|---|---|---|---|
| `mosaic` is `.`, `parent_alleles` lists several alleles (or the row is `H1`) | A distinct genome | Another sample's genome, through barcode cross-talk or contamination; or a mosaic whose parent is rarer than it or not reported, which only the more frequent rows can explain | Look for the same sequence among the major haplotypes of other samples of the run. In the split table, a row that becomes a mosaic once rarer rows gain their share is folded too. |
| `mosaic` is `.`, `parent_alleles` lists one or two alleles | A near-copy: a genome with a few alleles of its own | A polymerase error made in an early PCR cycle, when few templates went in | Its alleles are PASS calls, and a haplotype fewer than three independent events from another is reported only when it holds at least 2% of the molecules. An independent PCR from the same RNA brings a real near-copy back at a similar frequency, but not an early PCR error. |
| `mosaic` is set | A mosaic: pieces of more frequent genomes | PCR template switching (a chimera), or a real recombinant | See below. |

**Mosaics.** A PCR chimera and a real recombinant copy the same parents, so the sequence cannot tell them apart. These can:

- *Other samples.* PCR joins only genomes that share a tube. If the same sequence is found in another sample of the same host (another timepoint or tissue) in which one of its parents is absent, PCR did not make it from that pair. `reconstruct` calls a row a mosaic only when both parents are in its block, so in such a sample the row has `mosaic` = `.`.
- *Alleles of its own.* A real recombinant that has gone on replicating gathers alleles that neither parent has. A mosaic is allowed at most one such allele; with two or more, the row is reported as a genome and `parent_alleles` lists them.
- *Its siblings.* PCR switching happens anywhere along the amplicon, so it makes many mosaics of the same parents, with switches all along the genome, in both orders, each at a few percent at most. One mosaic far more frequent than the others of the same parents deserves a closer look. This is a hint, not a test: PCR has favoured switch points, and single mosaics vary widely in frequency.
- *How much of the sample is mosaic.* The summary counts mosaics and their molecules. Long amplicons from a sample with two or more divergent genomes can hold more mosaic molecules than intact ones; a sample with one dominant genome shows few, because a switch between identical templates leaves no trace.
- *Replicates.* Each PCR makes its own mosaics. A real recombinant comes back in an independent amplification of the same RNA at a similar frequency; a PCR mosaic's frequency does not reproduce, although favoured switch points can make the same mosaic again at a low level.
- *The library.* The definite answers are in how the library is made: single-genome amplification (limiting dilution, one template per reaction), unique molecular identifiers attached before PCR (the reads of each original molecule collapse to its consensus), fewer cycles, or no PCR. A library made without PCR shows almost no mosaics.

**Genome shares.** On a library that went through PCR, the split table gives each genome back the molecules that switching spread over mosaics. A real recombinant is folded into its parents too, so read the unsplit table to see what was folded.

**Lineage shares.** Each row sits below its nearest more frequent genome, so the clade of `H1` is the whole phase block apart from mosaics. A row many alleles from its parent starts a lineage of its own: its `clade_frequency` is that lineage's share, and the parent's lineage keeps the rest of the parent's clade. No number of alleles is a cut-off; `parent_alleles` lists them for you to judge.

**Primers and the amplification scheme.** Give `--primers` (BED) for amplicon data: a primer writes its own sequence into every product, and where the template differs that makes a false allele, so primer bases are left out of the alleles. The scheme cannot tell a real recombinant from a PCR mosaic. With nested PCR, the reads that end at an outer primer were copied in the first round only and carry fewer mosaics, which shows over a whole sample that its mosaics were made by PCR; a library holds too few such reads to judge a single mosaic. How many mosaics a PCR makes depends on the polymerase, extension time, amount of template and cycles, so the scheme does not predict it either; the summary reports how many there were.

**Frequencies and input.** RT-PCR copies the genomes that went into the tube, and the first cycles decide their proportions. When few genomes go in, a variant present once in 200 can be lost or can reach several percent. A frequency below about one over the number of input genomes (from the viral load and the volume of RNA used) says little about the sample.

## `minorcall replicates`

| ID | Number | Type | Meaning |
|---|---|---|---|
| `NREP` | 1 | Integer | Replicates in which the allele PASSes |
| `NSEEN` | 1 | Integer | Replicates with any record for the allele; counts filtered candidates only for inputs made with --keep-filtered |
| `DP` | 1 | Integer | Usable molecule depth summed over replicates with a record |
| `AD` | R | Integer | Reference then alternate molecule depths summed over replicates with a record |
| `AF` | A | Float | Alternate molecules over the pooled `DP` of the replicates with a record (as in `call`, molecules showing another allele are in `DP` but not in `AD`) |
| `PCORR` | A | Float | Largest Bonferroni-corrected error-test probability among the PASS replicates (the weakest evidence) |
| `REPHET` | 1 | Float | Smallest pairwise Fisher p-value of the allele-fraction difference between replicates, times the number of pairs. Informational; not used to filter, because template sampling makes true variants disagree |

The `FORMAT` fields `DP`, `AD`, `AF` and `FT` give each replicate's own depth, counts, fraction and filter (`.` where the replicate has no record). `REPLICATE_SUPPORT` marks alleles that PASS in fewer replicates than `--min-replicates`.

For technical replicates only (independent library preparations or sequencing runs of the same extract); biological replicates differ in their true variants.

## `minorcall consensus`

Writes an 80-column wrapped consensus FASTA built from called variants (`PASS` records by default unless `--include-filtered`). Sequence names keep the reference FASTA contig IDs unless `--name` (single-contig override) or `--prefix` is set.

- **Variant selection.** SNVs (and length-preserving MNVs) apply when their allele fraction meets `--min-af` (default `0.5`), and indels apply when their fraction meets `--min-af-indel` (defaults to `--min-af`, skipped with `--no-indels`). Allele fraction is read from `INFO/AFALL` on SNVs with spanning deletions when present, otherwise `INFO/AF`, `FORMAT/AF`, `FORMAT/GT`, or `1.0` for bare VCFs.
- **Long-read indel-pair windows.** With `--bam` on long reads, recurrent length-neutral deletion+insertion pairs (`<= 3 bp` each, `<= 10 bp` apart, `>= 5` reads and `>= 50%` over the pair, outside short tandem repeats, `--mask`, low-depth sites, and `--primers`) define `+/-8 bp` windows read base for base from clean reads spanning the window (respecting `--min-mapq`, `--min-baseq`, split-read junctions, and primer overhangs; keeping windows where at least half of pair reads span it, half of spanning reads are clean, and `< 25%` carry non-pair indels at any position). Inside kept windows, positions take the majority base (`>= min_af.max(0.5)` and `>= 3` reads, or IUPAC with `--iupac-min-af`), keeping the reference base on exact 50:50 Ref/Alt ties and picking alphabetically on Alt1/Alt2 ties; VCF calls overlapping a kept window are not applied.
- **Masking and IUPAC ambiguity.** With `--bam`, positions whose usable molecule depth is below `--min-depth` (default `10`, counting high-depth deletions toward depth) are masked alongside any `--mask` BED intervals using `--mask-char` (`N`, `-`, or `lower`). With `--iupac-min-af`, unmasked SNV positions where at least two alleles reach the threshold receive the matching IUPAC code; `--ambiguous-indel` controls whether indels between `--iupac-min-af` and `--min-af-indel` are kept as reference (`skip`) or masked (`mask`). `--trim-ns` strips leading and trailing `N`/`-` bases from each contig.
- **Liftover chain (`--chain`).** Optional UCSC chain file mapping reference coordinates to consensus coordinates (including clipped starts when `--trim-ns` is set).
- **Stderr summary.** Unless `-q` is given, reports contigs, total reference/output bases, covered bases and median depth (when `--bam` is provided), applied SNVs/indels/MNVs, `bases read through indel pairs` (with each stretch's reference/consensus bases and clean/spanning read counts), IUPAC/masked/trimmed bases, resolved conflicts and unsupported records. With `--bam`, it also lists the sites where at least 80% of reads differ from the reference but no VCF call was applied (the first five, with the share of reads and, for a deletion in a homopolymer, the run), such as a filtered variant or an indel too near a contig end to be called.

## Audit JSON

`platform.provenance.basecall_model` preserves a full basecaller model identifier
(for example, `dna_r10.4.1_e8.2_400bps_sup@v5.0.0`) with its source. This keeps
configuration details beyond the separate chemistry, accuracy and version fields
for both R9 and R10. An accuracy-only selector such as `sup` leaves the full model
unknown; distinct identifiers are reported as conflicting. This metadata changes
no calling thresholds. `platform.provenance.chemistry` comes from the header or read
names, or from `--platform ont-r9`/`ont-r10` (source `--platform`) when they do not say.

The audit file written by `call` records the settings, test counts, candidate and PASS counts, excluded observations, the fitted error models (including `summary.snv_context.block_bp`, the cross-fitting block size up to 1,000 bp scaled down on short targets), optional `summary.depth_capping` (`cap`, `peak_raw_depth`, `capped_bins` when local depth exceeds `--max-depth`), and `significant_calls_by_af` (alleles that pass every filter except `LOW_AF`, by allele-fraction band and per 10 kb). It is meant for reading by people and scripts that need to know how a VCF was made; its keys can change between versions. `platform` holds the platform taken (`illumina`, `nanopore`, `hifi`, or `unknown` when only read length or indel rate decided), `reads` (`short` or `long`), the `evidence` that decided, `indels_per_kb` (counting only indel alleles in under half of the spanning reads), `median_aligned_length` and `sampled_reads`, and `provenance`: `chemistry` (`R9.4.1`, `R10.4.1`), `pore_speed` (`260 bps`, `400 bps`), `basecaller` (with version), `model_accuracy` (`fast`, `hac`, `sup`), `model_version` and `aligner` (with version and preset), each as `{value, source}` read from `@RG` `DS`/`PM`, `@PG` (`ID`, `VN`, `CL`) and, when present, `basecall_model_version_id=` in read names. A field is `unknown` without evidence and `conflicting (A vs B)` when sources disagree. It is recorded and printed for long reads only and changes no call. `base_qualities` is `{"kind": "informative"}`, `{"kind": "constant", "value": Q}` (99% of sampled bases share one value; `call` then rebuilt the qualities from the alignment) or `{"kind": "missing"}`. `summary.sensitivity` holds the SNV detection-limit estimate shown in the report: `median_depth`, `error_test_molecules` and `error_test_limit` (alternate molecules the error test needs at the median depth, and that as a fraction), `min_alt_count_limit`, `effective_limit` and `binding` (what sets it: `error test`, `--min-alt-count` or `--min-af`), `detectable_1pct` and `detectable_5pct` (the fraction of callable bases where a true allele at that fraction has at least an 80% chance of enough alternate molecules to pass the error test and the filters), `below_min_depth` and `per_alt_error_rate`. It models sequencing error only and is an optimistic bound.

In `summary.snv_context_model`, `site_mixing` is the fitted site-to-site
variation of the SNV error rate: `phi`, the variance of the gamma multiplier of a
site's error rate; `excess`, the `[share of molecules, weight]` pairs of a site's
excess (share 0 for none; the weights sum to 1), without the excesses set aside;
and `set_aside`, the share of training sites whose excess is on 0.5% or more of
their molecules, set aside as possible variants rather than counted as error.
It is a single pooled fit to residuals against cross-fitted base/context means.
`dispersion_sites` counts site/alternate residual records, not distinct physical
positions. The base rates and context coefficients withhold the tested block's
fold; the pooled site variation and the choice of context factors do not form a
fully nested fit.

The CIGAR indel model withholds the tested reference fold from its mean.
Its insertion/deletion `dispersion` summaries pool residuals over all folds;
the variance is therefore not fold-withheld. Counts behind these fits are
site/class records, rather than unique physical coordinates.
