# Native alignment-quality validation (2026-10-27)

`minorcall alnqual` and automatic `call` preparation share one native Rust
implementation of LoFreq-style extended base-alignment (`lb`) and indel
alignment (`ai`/`ad`) qualities. It uses a banded glocal forward/backward
pair-HMM with the Illumina transition parameters inspected in LoFreq 2.1.5,
and sums posterior support across equivalent repeat placements. Tags are
Phred+33 strings in BAM query order; each indel value is stored at the query
base before its CIGAR event. The standalone command streams an indexed,
coordinate-sorted BAM to a new indexed BAM. Automatic preparation uses a
temporary BAM and removes it after calling.

## Tag differential

The source-informed Rust port was compared to LoFreq 2.1.5's `alnqual -b`
output on exactly the same alignments and reference. The opt-in Rust test is
reproducible with:

```sh
MINORCALL_ALNQUAL_COMPARE_BAM=benchmarks/dev_indel_validation/prepared.bam \
MINORCALL_ALNQUAL_COMPARE_FASTA=benchmarks/dev_indel_validation/ref.fa \
cargo test --offline optional_lofreq_tag_differential -- --nocapture
```

For the 120-read synthetic indel fixture, native `ai` matched LoFreq byte for
byte on 32/32 reads with that tag and `ad` on 16/16. Native `lb` matched on
104/120 reads; the 16 mismatches changed one Phred character near an
alignment edge. The first 20,000 alignments of the supplied
`nCoV_714_psg_0` prepared BAM gave 17/17 exact `ai`, 514/514 exact `ad`, and
19,781/20,000 exact `lb`. These are tag comparisons, not variant truth or a
calibration test. `lb` parity is explicitly incomplete.

The same opt-in test can inspect the real prepared BAM in `$WORK` from
the [real-sample comparison](real_sample_comparison.md) by setting
`MINORCALL_ALNQUAL_COMPARE_BAM` to that path,
`MINORCALL_ALNQUAL_COMPARE_FASTA` to the mapping FASTA, and
`MINORCALL_ALNQUAL_COMPARE_LIMIT=20000`.

## Operational checks and limits

The integration suite checks standalone BAM annotation and index creation,
automatic preparation from missing tags, equality of VCF output between
automatic and explicit preparation, existing-tag preservation, BI/BD
calibration before annotation, and explicit abstention when automatic
annotation is disabled. Unit tests cover insertion/deletion anchor placement
on both strands and missing base qualities. The HMM uses bounded state and
abstains when the alignment cannot be resolved. Native `ai`/`ad` generation
currently supports CIGAR indels up to 16 bp, as in the inspected LoFreq code.
When one read has both a supported and an over-limit event of the same type,
native preparation leaves that entire `ai` or `ad` tag absent rather than
encoding the over-limit anchor as a high-quality placeholder. Longer events
can use supplied valid tags, but missing native tags remain a quality
limitation. The caller's allele test and filters still differ from
LoFreq, even where tag bytes match.

No independent truth mixture established the accuracy of the empirical BI/BD
calibration or of the resulting indel calls. LoFreq's pair-HMM uses Illumina
parameters here; other technologies need separate validation. The Rust port
is not claimed to be an exact LoFreq implementation.
