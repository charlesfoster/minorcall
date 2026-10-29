# Real-sample LoFreq comparison (2026-10-27)

This is an allele-agreement check on the supplied `nCoV_714_psg_0` sample, not a
truth benchmark. The reference below is the mapping reference recorded by the
VarTracker manifest, **not** the sample consensus. The original VarTracker run
used LoFreq with `--no-baq --call-indels --no-default-filter`, then an additional
quality threshold and strand-bias filtering. Its final 744-record VCF is not the
same endpoint as a raw LoFreq call.

## Inputs and preparation

- Input BAM (`$BAM`; the supplied sample's aligned BAM, not distributed with this repository); SHA-256 `efa700e0cb51ccc5ba402178918851c6672ec663d8ecb8a4fc69146ad482293a`.
- Mapping reference (`$REF`; the `NC_045512` FASTA recorded in the VarTracker manifest); SHA-256 `4a81c8deb76b8a8201f58185c7c17db724427443f6025d136210e99116eba81c`. Its contig is `NC_045512.2`, length 29,903.
- BAM: coordinate sorted and indexed; 745,183 alignment records, of which 743,160 are mapped. BI/BD existed on 744,659 records, but no `ai`, `ad`, or `lb` tags existed. The input has 17,218 CIGAR-indel records.
- Tools: LoFreq 2.1.5 (2024-12-10 build, commit unknown), samtools/bcftools 1.23.1, minorcall `0.2.0-dev.1` development tree. No primer/target BED was applied because a primer scheme was not available in this sample directory.

LoFreq `alnqual` added `lb` to 744,659 records, `ai` to 2,775 records, and
`ad` to 14,276 records. The same prepared, indexed BAM was then passed to both
callers. These are the commands, with `REF` and `BAM` set to the files
described above and `WORK` to a scratch directory:

```sh
lofreq alnqual -b "$BAM" "$REF" > $WORK/minorcall-real-prepared.bam
samtools index $WORK/minorcall-real-prepared.bam
lofreq call --no-baq --call-indels --no-default-filter \
  -f "$REF" -o $WORK/minorcall-real-lofreq.vcf \
  $WORK/minorcall-real-prepared.bam
./target/release/minorcall call --reference "$REF" \
  --bam $WORK/minorcall-real-prepared.bam \
  --output $WORK/minorcall-real-minorcall.vcf \
  --call-indels --require-indelqual --no-default-filter \
  --alignment-mode lofreq-lb --threads 4
```

`--require-indelqual` ensured this comparison used the sample's BI/BD tags,
without invoking the new empirical calibration. Minorcall used LoFreq's `lb`
tag; LoFreq's `--no-baq` reproduces the source VarTracker command. Thus the
alignment-error policies are still different. Other material differences are
minorcall's per-ALT strand filter, fixed genome-wide Bonferroni families,
overlapping-mate collapse, and conservative indel event-type test. LoFreq
reported 75,348 substitution tests and 6,086 indel tests; minorcall declared
89,709 and 59,806 respectively.

## Allele agreement

LoFreq's VCF lacked a contig header declaration, so a comparison copy gained
`##contig=<ID=NC_045512.2,length=29903>` before `bcftools norm -f "$REF" -c e`.
No allele fields were changed. Both VCFs normalized with zero realigned lines.
The counts below are produced by
[`compare_normalized_vcfs.py`](../benchmarks/compare_normalized_vcfs.py) from
the normalized VCFs.

| Type | LoFreq raw emitted | Minorcall candidates | Minorcall PASS | Shared candidates | Shared PASS | LoFreq absent as minorcall candidate | Minorcall PASS absent from LoFreq |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| SNV | 203 | 43,011 | 65 | 203 | 62 | 0 | 3 |
| Indel | 674 | 6,694 | 611 | 669 | 530 | 5 | 81 |

Of the 141 LoFreq SNVs that minorcall emitted but filtered, 102 failed
`STRAND_BIAS`, 26 failed `ERROR_TEST`, and 13 failed both. Of the 139 shared
LoFreq indels filtered by minorcall, 104 failed `ERROR_TEST`, 26 failed
`INDEL_QUALITY_INCOMPLETE`, eight failed both, and one failed `STRAND_BIAS`.
The five LoFreq deletion alleles absent from minorcall candidates were at
positions 15,021, 23,552, 23,558, 26,779, and 29,716. Their direct CIGAR
deletion reads had no `ad` alignment-quality tag in the prepared BAM (0 of
16, 11, 14, 6, and 5 inspected reads respectively), so minorcall abstained.
LoFreq warned that some indel calls lacked indel alignment quality. The counts
of missing CIGAR tags are a direct observation; they do not establish LoFreq's
internal reason for emitting each allele.

Among shared alleles, the median absolute AF difference was 0.000592 for SNVs
and 0.000155 for indels. Denominators differ because of read and right-flank
eligibility rules. Neither caller is a truth set, so these overlaps are not
precision, recall, or calibration estimates. The supplied directory does not
contain an independently characterized mixture for this sample.

Minorcall's 49,705 candidate records passed its semantic VCF validator and
`bcftools norm -f "$REF" -c e`. LoFreq's AF/SB metadata prompted bcftools
warnings; the header repair above was needed for independent normalization.
The `/usr/bin/time -l` wrapper printed approximately 84 s for LoFreq and 40 s
for minorcall, then returned status 1 because sandboxed `sysctl kern.clockrate`
was denied. No reliable peak-RAM measurement was obtained, and these timings
are not presented as a performance comparison.
