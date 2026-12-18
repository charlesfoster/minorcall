# minorcall

`minorcall` is a standalone Rust tool for low-frequency SNV and short indel calling, technical-replicate concordance, consensus construction, haplotype phasing/reconstruction, and amino-acid annotation in viral deep sequencing (Illumina, Oxford Nanopore, PacBio HiFi/CLR). It reads one coordinate-sorted, indexed BAM and its reference FASTA with no external runtime dependencies.

## Install

Build from source (Rust 1.87+, C compiler, `cmake`; `htslib` builds from source):

```sh
cargo build --release --locked
```

Or build the container:

```sh
docker build -t minorcall .
docker run --rm -v "$PWD":/data minorcall call -r ref.fa -b sorted.bam -o calls.vcf.gz
```

## Quick start

```sh
# 1. Call low-frequency SNVs and indels (writes calls.vcf.gz and calls.vcf.gz.audit.json)
minorcall call -r ref.fa -b sorted.bam -o calls.vcf.gz -t 4

# 2. Optional: keep variants concordant across technical replicates
minorcall replicates rep1.vcf.gz rep2.vcf.gz -o concordant.vcf.gz

# 3. Build a population consensus FASTA (with low-depth masking and liftover chain)
minorcall consensus -r ref.fa --vcf calls.vcf.gz -b sorted.bam -o consensus.fa --chain ref_to_cons.chain

# 4. Reconstruct extended haplotypes, FASTAs, and per-read assignments
minorcall reconstruct -r ref.fa -b sorted.bam --vcf calls.vcf.gz \
  -o haplotypes.tsv --read-assignments read_haplotypes.tsv -t 4

# 5. Annotate variants (and optionally observed codons or haplotype effects) from GFF3
minorcall annotate calls.vcf.gz -r ref.fa -g genes.gff3 \
  --haplotypes haplotypes.tsv --haplotype-effects effects.tsv -o annotated.vcf.gz
```

**Input requirements:** BAMs (not CRAM) must have `SO:coordinate` headers, a `.bai` or `.csi` index, base qualities (`*` is rejected), and contig names/lengths matching the reference FASTA. Anonymous paired reads must have unique R1/R2 endpoints within each read group. File outputs write a full report to `OUTPUT.log` (streamed to stderr with `--verbose`, silenced with `--quiet`).

## Subcommands

| Command | Purpose | Main inputs & outputs |
|---|---|---|
| `call` | Call SNVs and short indels (`PASS` by default) | `-r`, `-b`, `-o` (VCF/VCF.GZ/BCF) + `--audit` JSON |
| `replicates` | Keep alleles concordant across technical replicates | 2+ VCF/VCF.GZ/BCF files -> `-o` merged VCF |
| `consensus` | Build consensus FASTA directly from VCF + optional BAM | `-r`, `--vcf`, `-b` -> `-o` FASTA + optional `--chain` |
| `reconstruct` | Infer extended haplotypes across overlapping windows | `-r`, `-b`, `--vcf` -> `-o` TSV, `.fasta`, `.split.tsv`/`.fasta`, `--read-assignments` |
| `haplotype` | Count exact model-free patterns spanned end-to-end by molecules | `-r`, `-b`, `--vcf` -> `-o` TSV |
| `annotate` | Add `INFO/MCSQ` amino-acid effects from GFF3 | VCF, `-r`, `-g` -> `-o` VCF, optional `--codon-table` and `--haplotype-effects` |

Run `minorcall <subcommand> --help` for the complete option list and defaults, and see [docs/output-fields.md](docs/output-fields.md) for every INFO, FORMAT, FILTER, TSV, and audit field.

## Key options (`minorcall call`)

| Group | Options & defaults |
|---|---|
| Input / output | `-r/--reference`, `-b/--bam`, `-o/--output` (`-` for stdout), `--output-format vcf\|vcf-gz\|bcf`, `--audit`, `-s/--sample` (default: `@RG` `SM`, else BAM name), `--platform auto\|illumina\|ont\|ont-r9\|ont-r10\|hifi\|clr` |
| Targeting | `--targets` BED, `--primers` BED (both 0-based half-open; contigs missing from the reference are skipped) |
| Read & call filters | `--min-mapq` 20, `--min-baseq` 10 (20 on Nanopore/HiFi/CLR), `--min-depth` 10, `--min-alt-count` 2, `--alpha` 0.05 (Bonferroni-corrected), `--include-duplicates` |
| Allele-fraction floor | `--min-af` (default off; adds `LOW_AF` below threshold), `--min-af-indel` (defaults to `--min-af`) |
| Indels | Enabled by default (`--no-indels` for SNVs only), `--max-indel-len` 50 |
| Controls & genotyping | `--control BAM` (repeatable; filters `IN_CONTROL`), `--genotype-min-af F` (adds haploid `GT` for external tools) |
| Output & performance | `--max-depth` 100000 (`0` disables subsampling), `-t/--threads` 1 (deterministic), `--keep-filtered`, `-q/--quiet`, `-v/--verbose`, `--no-color` |
| Advanced (`--help`) | `--strand-alpha` 0.001, `--strand-test fisher\|sor\|both`, `--sor-max` 3, `--chunk-size`, `--disable-linkage-rescue`, `--snv-train-depth` 10000 (`0` trains on all reads) |

## Behavior notes

- **Statistical calling:** SNV error probabilities (`Pb`, `Pm`, extended BAQ `Pa` on short reads) and per-class indel error rates are learned directly from the sample via cross-fitted reference blocks, without external quality-tag steps. Indels are scored by comparing reads against predicted reference and alternate haplotypes rather than trusting raw gap placement, and molecule mates overlapping on opposite strands are collapsed (`MPA`/`MPD`).
- **Allele-fraction floors & controls:** `--min-af` defaults to `0` so all statistically significant candidates are visible; typical practice is `0.01` for within-host minor variants and `0.05` for consensus/transmission work. Below ~1%, library and RT-PCR hotspots cannot be separated from real variants in a single sample; use `--control` or `minorcall replicates` (technical replicates only).
- **Amplicon primers (`--primers`):** Designed for end-to-end amplicon reads (e.g. ARTIC ligation/amplicon libraries), not tagmented (Nextera/Tn5) libraries. Masks bases in or just outside primer ends (including up to 25 bp soft-clipped long-read overhangs unless primer-trimmed) and stratifies strand and read-end tests by amplicon.
- **Long reads (ONT / PacBio):** Platform and Nanopore chemistry are inferred from BAM headers/read lengths/indel rates or set via `--platform`. Bases within 30 bp of a split-read join or 2 bp of an alignment indel are excluded from SNV counts; constant archive qualities are rebuilt from alignments into a temporary BAM; and low-fraction 1–2 bp indels require `--control`, haplotype linkage (`HLINK`), run-length EM support (`RLAF`/`RLLR`), or clean non-homopolymer context (`IEQ`).
- **Consensus (`minorcall consensus`):** Applies `PASS` variants at `>= --min-af` (`0.5` default) without external `bcftools`/`bgzip` steps, masks sites below `--min-depth` (from `--bam`) or in `--mask`, and supports `--iupac-min-af`, `--ambiguous-indel`, `--trim-ns`, and UCSC `--chain` liftover. On long reads, recurrent length-neutral deletion+insertion pairs (`<= 3 bp`, `<= 10 bp` apart, outside tandem repeats/masks/primers) are read base-for-base from clean reads so clustered substitutions are not stuck on the reference.
- **Haplotypes & annotation:** `reconstruct` chains overlapping `--max-span` windows, flags and splits PCR/recombinant mosaics (`haplotypes.tsv` + `haplotypes.split.tsv`, consensus/sites FASTAs, `--read-assignments`, and `scripts/plot_mosaic.py`); `haplotype` gives model-free end-to-end molecule counts. `annotate` adds `INFO/MCSQ` from GFF3 (handling spliced/frameshifted CDS and mature peptides), optional `--bam` codon counts (`--codon-table`), and combined haplotype effects (`--haplotypes`/`--phase` with `--haplotype-effects`).

## Verify

```sh
minorcall --version
cargo test --offline
python3 -m unittest discover -s tests -p 'test_*.py'
```

## Documentation & licence

- Output fields, filters, haplotype tables, and audit JSON: [docs/output-fields.md](docs/output-fields.md)
- The Poisson-binomial SNV error-merging test builds on Wilm et al. (*Nucleic Acids Research* 2012, 40:11189–11201); outputs conform to VCFv4.5.
- Licence: [MIT](LICENSE)
