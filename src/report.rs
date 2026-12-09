//! Terminal presentation of a `call` run. Everything here renders strings from
//! counters already kept in [`CallSummary`], so the screen cannot disagree with
//! the audit JSON. Callers decide where to print and whether to print at all.

use crate::{CallSummary, ProgressEvent, Stage};
use std::path::Path;
use std::time::Duration;

/// Glyph and colour policy. `plain` is safe for logs and pipes.
#[derive(Clone, Copy, Debug)]
pub struct Style {
    color: bool,
    unicode: bool,
}

impl Style {
    pub fn plain() -> Self {
        Self {
            color: false,
            unicode: false,
        }
    }

    pub fn rich() -> Self {
        Self {
            color: true,
            unicode: true,
        }
    }

    /// Rich output only on an interactive terminal that has not opted out
    /// through `--no-color`, `NO_COLOR`, or `TERM=dumb`.
    pub fn detect(is_terminal: bool, no_color_flag: bool) -> Self {
        let dumb = std::env::var("TERM").is_ok_and(|term| term == "dumb");
        let no_color = std::env::var_os("NO_COLOR").is_some_and(|value| !value.is_empty());
        if is_terminal && !dumb && !no_color && !no_color_flag {
            Self::rich()
        } else if is_terminal && !dumb {
            Self {
                color: false,
                unicode: true,
            }
        } else {
            Self::plain()
        }
    }

    fn paint(&self, code: &str, text: &str) -> String {
        if self.color {
            format!("\x1b[{code}m{text}\x1b[0m")
        } else {
            text.to_owned()
        }
    }

    fn glyph(&self, unicode: &'static str, ascii: &'static str) -> &'static str {
        if self.unicode {
            unicode
        } else {
            ascii
        }
    }

    pub fn ok(&self) -> String {
        self.paint("32", self.glyph("✔", "ok"))
    }

    pub fn warn(&self) -> String {
        self.paint("33", self.glyph("⚠", "!"))
    }

    pub fn info(&self) -> String {
        self.paint("36", self.glyph("ℹ", "i"))
    }

    fn dim(&self, text: &str) -> String {
        self.paint("2", text)
    }

    fn bold(&self, text: &str) -> String {
        self.paint("1", text)
    }

    fn separator(&self) -> String {
        self.dim(self.glyph("·", "|"))
    }
}

/// Observed/nominal base-error ratio beyond which the report comments (either way).
const QUALITY_RATIO_WARN: f64 = 2.0;
/// Allele-fraction floors below this get the single-sample confirmation warning.
const ULTRA_LOW_FLOOR: f64 = 0.005;

/// Thousands-separated integer, e.g. `282,760`.
pub fn thousands(value: u64) -> String {
    let digits = value.to_string();
    let mut groups = Vec::new();
    let mut end = digits.len();
    while end > 3 {
        groups.push(&digits[end - 3..end]);
        end -= 3;
    }
    groups.push(&digits[..end]);
    groups.reverse();
    groups.join(",")
}

fn plural(n: u64, one: &str, many: &str) -> String {
    format!("{} {}", thousands(n), if n == 1 { one } else { many })
}

/// Compact duration such as `8s`, `2m05s`, or `1h03m`.
pub fn duration(d: Duration) -> String {
    let seconds = d.as_secs();
    if seconds >= 3600 {
        format!("{}h{:02}m", seconds / 3600, (seconds % 3600) / 60)
    } else if seconds >= 60 {
        format!("{}m{:02}s", seconds / 60, seconds % 60)
    } else {
        format!("{seconds}s")
    }
}

/// One-line banner printed before any work starts.
pub fn header(version: &str, bam: &Path, threads: usize, style: &Style) -> String {
    let name = bam.file_name().map_or_else(
        || bam.display().to_string(),
        |n| n.to_string_lossy().into_owned(),
    );
    let sep = style.separator();
    format!(
        "{} {version}  {sep}  {name}  {sep}  {}\n",
        style.bold("minorcall"),
        plural(threads as u64, "thread", "threads")
    )
}

/// Transient status line for a TTY, redrawn in place. `eta` is for the calling
/// stage only; preparation time is not folded into it.
pub fn live_line(event: &ProgressEvent<'_>, eta: Option<Duration>, style: &Style) -> String {
    let label = |text: &str| style.dim(&format!("{text:<8}"));
    let body = match event.stage {
        Stage::LearningIndelErrors => {
            format!("{}  learning indel error rates...", label("Prepare"))
        }
        Stage::CalibratingBaseQualities => {
            format!("{}  learning substitution error rates...", label("Prepare"))
        }
        Stage::Calling => {
            let total = event.total_chunks.max(1);
            let completed = event.completed_chunks.min(total);
            let fraction = completed as f64 / total as f64;
            let width = 24;
            let filled = (fraction * width as f64).round() as usize;
            let bar = if style.unicode {
                format!(
                    "{}{}",
                    style.paint("36", &"━".repeat(filled)),
                    style.dim(&"─".repeat(width - filled))
                )
            } else {
                format!("[{}{}]", "#".repeat(filled), "-".repeat(width - filled))
            };
            let eta = eta.map_or_else(|| "...".to_owned(), duration);
            format!(
                "{}  {bar} {:>3.0}%  {}:{}  ETA {eta}  {}  {} SNV {} indel PASS",
                label("Call"),
                fraction * 100.0,
                event.contig,
                thousands(event.position),
                style.separator(),
                event.pass_snvs,
                event.pass_indels,
            )
        }
    };
    format!("\r\x1b[2K  {body}")
}

/// Clears the transient status line.
pub const CLEAR_LINE: &str = "\r\x1b[2K";

/// Everything the final report needs besides the summary counters.
pub struct Report<'a> {
    pub summary: &'a CallSummary,
    /// Long reads: the long-read error models were used.
    pub long_reads: bool,
    /// The platform taken, why, and the measured indel rate (`ReadDetection::describe`).
    pub platform: String,
    /// Long reads: chemistry, basecaller and aligner lines (`Provenance::describe_lines`).
    pub provenance: Vec<String>,
    /// What had to be guessed about the platform and what to pass to settle it
    /// (`ReadDetection::notices`).
    pub platform_notices: Vec<String>,
    /// `--platform hifi` or a PacBio BAM.
    pub hifi: bool,
    /// PacBio BAM whose high indel rate or `map-pb` preset points to legacy CCS/CLR rather than HiFi.
    pub hifi_legacy_indels: bool,
    /// Long reads without a control: indels of one or two bases are held back (filtered).
    pub small_indels_held: bool,
    /// Long reads: the fractions below which those indels are held, in or next to homopolymers
    /// and elsewhere.
    pub small_indel_floors: (f64, f64),
    /// Without `--primers`: the share of alignment ends that pile up, when the
    /// reads look like amplicons and do not plainly have clipped primers.
    pub primers_in_reads: Option<f64>,
    pub call_indels: bool,
    pub emit_filtered: bool,
    pub max_indel_len: usize,
    /// Allele-fraction floors in force (0 = off).
    pub min_af: f64,
    pub min_af_indel: f64,
    /// `None` when the VCF streams to standard output.
    pub output: Option<&'a Path>,
    pub audit: Option<&'a Path>,
    /// Where the full report is written, when the terminal shows the short one.
    pub log: Option<&'a Path>,
    /// Print the explanation under each note, not only its headline.
    pub detail: bool,
    pub elapsed: Duration,
}

fn table(rows: &[[String; 3]], style: &Style) -> String {
    let header = ["", "candidates", "PASS"];
    let mut widths = header.map(str::len);
    for row in rows {
        for (width, cell) in widths.iter_mut().zip(row) {
            *width = (*width).max(cell.chars().count());
        }
    }
    let u = style.unicode;
    let (h, v) = if u { ("─", "│") } else { ("-", "|") };
    let rule = |left: &str, mid: &str, right: &str| {
        let cells: Vec<String> = widths.iter().map(|w| h.repeat(w + 2)).collect();
        style.dim(&format!("{left}{}{right}", cells.join(mid)))
    };
    let line = |cells: Vec<String>, pad: &dyn Fn(usize, &str) -> String| {
        let bar = style.dim(v);
        let inner: Vec<String> = cells
            .iter()
            .enumerate()
            .map(|(i, c)| format!(" {} ", pad(i, c)))
            .collect();
        format!("{bar}{}{bar}", inner.join(&bar))
    };
    let mut out = String::new();
    let (top, mid, bottom) = if u {
        (("┌", "┬", "┐"), ("├", "┼", "┤"), ("└", "┴", "┘"))
    } else {
        (("+", "+", "+"), ("+", "+", "+"), ("+", "+", "+"))
    };
    out.push_str(&format!("  {}\n", rule(top.0, top.1, top.2)));
    let head: Vec<String> = header.iter().map(|s| (*s).to_owned()).collect();
    out.push_str(&format!(
        "  {}\n",
        line(head, &|i, c| {
            let text = format!("{c:<w$}", w = widths[i]);
            style.dim(&text)
        })
    ));
    out.push_str(&format!("  {}\n", rule(mid.0, mid.1, mid.2)));
    for row in rows {
        out.push_str(&format!(
            "  {}\n",
            line(row.to_vec(), &|i, c| {
                if i == 0 {
                    format!("{c:<w$}", w = widths[i])
                } else {
                    format!("{c:>w$}", w = widths[i])
                }
            })
        ));
    }
    out.push_str(&format!("  {}\n", rule(bottom.0, bottom.1, bottom.2)));
    out
}

/// The static report printed after a successful run.
/// The small-indel floor as the report states it: "40%", or "30% (20% outside homopolymers)".
fn floor_text((homopolymer, elsewhere): (f64, f64)) -> String {
    if homopolymer == elsewhere {
        format!("{:.0}%", homopolymer * 100.0)
    } else {
        format!("{:.0}% ({:.0}% outside homopolymers)", homopolymer * 100.0, elsewhere * 100.0)
    }
}

pub fn render(report: &Report<'_>, style: &Style) -> String {
    let s = report.summary;
    let label = |text: &str| style.dim(&format!("{text:<8}"));
    let cont = " ".repeat(8);
    let mut out = String::new();

    // Preparation steps actually taken, one line each.
    let mut prepare: Vec<String> = vec![format!("{} reads: {}", style.ok(), report.platform)];
    prepare.extend(report.provenance.iter().map(|line| format!("  {line}")));
    prepare.extend(report.platform_notices.iter().map(|line| format!("  note: {line}")));
    if let Some(c) = &s.snv_calibration {
        prepare.push(format!(
            "{} SNV error rates learned from {} sites (observed / nominal error {:.2})",
            style.ok(),
            thousands(c.training_sites),
            c.observed_over_nominal
        ));
    }
    if let Some(m) = &s.snv_context_model {
        let used = m.factors.iter().filter(|f| f.used).count();
        prepare.push(format!(
            "{} SNV context model: {used} of {} factors used; site error-rate variance {:.3}; {:.2}% of sites with an excess on {}% or more of molecules set aside as possible variants",
            style.ok(),
            m.factors.len(),
            m.site_mixing.phi,
            100.0 * m.site_mixing.set_aside,
            100.0 * crate::error_model::EXCESS_SPLIT
        ));
    }
    if let Some(m) = s.indel_model.as_ref().filter(|_| report.call_indels) {
        prepare.push(format!(
            "{} indel error rates learned from {} sites ({} alleles to test)",
            style.ok(),
            thousands(m.training_sites),
            thousands(m.candidate_alleles)
        ));
    }
    for (i, line) in prepare.iter().enumerate() {
        let lead = if i == 0 {
            label("Prepare")
        } else {
            cont.clone()
        };
        out.push_str(&format!("  {lead}{line}\n"));
    }

    out.push_str(&format!(
        "  {}{} {} sites visited in {}\n\n",
        label("Call"),
        style.ok(),
        thousands(s.visited_sites),
        duration(report.elapsed)
    ));

    // Results.
    let mut rows = vec![[
        "SNVs".to_owned(),
        thousands(s.candidate_alleles),
        thousands(s.pass_alleles),
    ]];
    if report.call_indels {
        rows.push([
            "indels".to_owned(),
            thousands(s.indel_candidate_alleles),
            thousands(s.indel_pass_alleles),
        ]);
    }
    out.push_str(&table(&rows, style));
    out.push('\n');

    // Notices: each says what happened, what it means, and where to look.
    let mut notices: Vec<(String, Vec<String>)> = Vec::new();
    if s.ambiguous_reference_bases > 0 {
        notices.push((
            format!(
                "{} {} of the reference are ambiguity codes (IUPAC), where nothing can be called",
                style.warn(),
                plural(s.ambiguous_reference_bases, "base", "bases")
            ),
            vec!["A consensus written with ambiguity codes marks the mixed sites themselves: call against a majority-base consensus.".to_owned()],
        ));
    }
    if let Some(dc) = s.depth_capping {
        notices.push((
            format!(
                "{} Depth capped at {}x in regions reaching {}x (deterministic molecule subsampling)",
                style.info(),
                thousands(dc.cap as u64),
                thousands(dc.peak_raw_depth),
            ),
            vec![format!(
                "{} bin(s) of {} bp exceeded --max-depth {}; the same molecule subset is kept across training and calling.",
                thousands(dc.capped_bins),
                crate::depth_cap::DEPTH_BIN,
                thousands(dc.cap as u64),
            )],
        ));
    }
    if let Some(c) = &s.snv_calibration {
        let ratio = c.observed_over_nominal;
        if ratio >= QUALITY_RATIO_WARN {
            notices.push((
                format!(
                    "{} Base qualities look overconfident: {ratio:.1}x more errors than labelled",
                    style.warn()
                ),
                vec!["Calls use the observed error rates; nominal qualities would overstate significance.".to_owned()],
            ));
        } else if ratio > 0.0 && ratio <= 1.0 / QUALITY_RATIO_WARN {
            notices.push((
                format!(
                    "{} Base qualities look underconfident: {:.1}x fewer errors than labelled",
                    style.info(),
                    1.0 / ratio
                ),
                vec![
                    "Calls use the observed error rates, which are lower than nominal.".to_owned(),
                ],
            ));
        }
    }
    if s.control_tested_alleles > 0 {
        let mut detail = vec![format!(
            "{} passing alleles were counted in the controls; see CTRL, CDP and CAD in INFO.",
            thousands(s.control_tested_alleles)
        )];
        if s.control_unclear_alleles > 0 {
            detail.push(format!(
                "{} kept although the controls are too shallow there to say (CTRL=unclear).",
                thousands(s.control_unclear_alleles)
            ));
        }
        notices.push((
            format!(
                "{} {} also in a control and filtered IN_CONTROL",
                style.info(),
                plural(s.control_filtered_alleles, "allele", "alleles")
            ),
            detail,
        ));
    }
    if report.call_indels && s.linkage_rescued_indels > 0 {
        notices.push((
            format!(
                "{} {} passed through linkage to nearby variants",
                style.info(),
                plural(s.linkage_rescued_indels, "indel", "indels")
            ),
            vec![
                format!(
                    "Their reads carry a nearby variant far more often than reads without the indel ({} tested); see LINK in INFO.",
                    s.linkage_tested_indels
                ),
            ],
        ));
    }
    if report.call_indels && s.haplotype_linkage_rescued_indels > 0 {
        notices.push((
            format!(
                "{} {} of one or two bases passed by linkage to a haplotype",
                style.info(),
                plural(s.haplotype_linkage_rescued_indels, "indel", "indels")
            ),
            vec![
                format!(
                    "Long reads: the reads of one haplotype, marked by a variant elsewhere on them, carry the indel and the other reads seldom do ({} tested); see HLINK in INFO.",
                    s.haplotype_linkage_tested_indels
                ),
            ],
        ));
    }
    let mut note = |glyph: String, headline: String, detail: Vec<String>| {
        notices.push((format!("{glyph} {headline}"), detail));
    };
    if report.long_reads {
        note(
            style.info(),
            if report.small_indels_held {
                format!("Long reads: indels of one or two bases below {} need --control or haplotype linkage to PASS", floor_text(report.small_indel_floors))
            } else {
                "Long reads".to_owned()
            },
            vec![
                "Bases beside the join of a split read are not used, no alignment-quality model is applied,".to_owned(),
                "and the default --min-baseq is 20. --platform illumina overrides the detection.".to_owned(),
                "Indels of one or two bases recur at the same sites at 5-20% (homopolymer slippage), too often to".to_owned(),
                format!("call from one sample; below {} they are filtered", floor_text(report.small_indel_floors)),
                "SMALL_INDEL_NEEDS_CONTROL unless a --control is deep enough at the site to have shown the".to_owned(),
                "allele at half its fraction (CTRL=absent), or the".to_owned(),
                "reads carrying the indel are those of one haplotype, marked by a variant elsewhere on them (HLINK),".to_owned(),
                "or, in a homopolymer run, the run lengths of all reads there carry it (RLAF).".to_owned(),
            ],
        );
    }
    if report.hifi && report.hifi_legacy_indels {
        note(
            style.warn(),
            "PacBio long reads: elevated indel rate suggests legacy CCS/CLR rather than HiFi".to_owned(),
            vec!["Long-read models were validated on HiFi CCS and ONT R10.".to_owned()],
        );
    }
    if let Some(share) = report.primers_in_reads {
        let headline = if report.long_reads {
            "Amplicon reads: with Nanopore data, residual primers cannot be told from platform errors; clip primers or use --primers"
        } else {
            "Amplicon reads whose primers look unclipped: clip primers or use --primers"
        };
        note(
            style.info(),
            headline.to_owned(),
            vec![
                format!(
                    "{:.0}% of alignment ends pile up at a few positions, as amplicon ends do.",
                    100.0 * share
                ),
                "Primer sequence is not the sample's and can show as recurring minor variants at primer sites.".to_owned(),
                "Give the scheme with --primers, or clip first (samtools ampliconclip). On short reads a clipped".to_owned(),
                "primer leaves a clip of its length and this note is withheld; Nanopore reads carry a longer".to_owned(),
                "adapter clip either way, so ignore this if the primers were clipped.".to_owned(),
            ],
        );
    }
    if !s.artifact_filtered.is_empty() {
        let parts: Vec<String> = s
            .artifact_filtered
            .iter()
            .map(|(name, n)| {
                let sole = s.artifact_sole_filter.get(name).copied().unwrap_or(0);
                format!("{name} {} ({} only by it)", thousands(*n), thousands(sole))
            })
            .collect();
        note(
            style.info(),
            format!("Artefact filters removed alleles: {}", parts.join(", ")),
            vec![if report.emit_filtered {
                "See SOR, SBP, SAF, SAR, ENDD, ENDB and ENDP in INFO.".to_owned()
            } else {
                "Not in the VCF unless --keep-filtered; see SOR, SBP, SAF, SAR, ENDD, ENDB and ENDP in INFO."
                    .to_owned()
            }],
        );
    }
    let skipped_long = s.indel_model.as_ref().map_or(0, |m| m.skipped_long_events);
    if report.call_indels && skipped_long > 0 {
        note(
            style.warn(),
            format!(
                "{} longer than --max-indel-len ({})",
                plural(skipped_long, "aligned indel", "aligned indels"),
                report.max_indel_len
            ),
            vec!["Not called; raise the limit to test them.".to_owned()],
        );
    }
    if s.skipped_quality_observations > 0 {
        let mut causes = Vec::new();
        for (n, what) in [
            (s.low_mapping_qualities, "low MAPQ"),
            (s.low_base_qualities, "low base quality"),
            (
                s.missing_mapping_qualities + s.missing_base_qualities,
                "missing quality",
            ),
            (s.missing_alignment_qualities, "missing alignment quality"),
            (s.junction_bases, "beside the join of a split read"),
            (s.primer_bases, "primer sequence"),
        ] {
            if n > 0 {
                causes.push(format!("{} {what}", thousands(n)));
            }
        }
        note(
            style.info(),
            format!(
                "{} skipped ({})",
                plural(
                    s.skipped_quality_observations,
                    "SNV observation",
                    "SNV observations"
                ),
                causes.join(", ")
            ),
            Vec::new(),
        );
    }
    let floor = report.min_af.min(report.min_af_indel);
    if floor > 0.0 && floor < ULTRA_LOW_FLOOR {
        notices.push((
            format!(
                "{} Ultra-low-frequency calls from one sample need confirming",
                style.warn()
            ),
            vec![
                "Single-sample calls below 0.5% include recurrent site-specific artefacts (RT-PCR, \
                 polymerase and sequencing hotspots at a constant 0.2-0.9%). They look like real minor \
                 variants in any one sample, for every variant caller. Confirm them with replicate \
                 libraries or a negative-control sample before relying on them."
                    .to_owned(),
            ],
        ));
    }
    let floored = s.af_bands.removed_by_floor_snv + s.af_bands.removed_by_floor_indel;
    if (report.min_af > 0.0 || report.min_af_indel > 0.0) && floored > 0 {
        let floor =
            if report.call_indels && (report.min_af - report.min_af_indel).abs() > f64::EPSILON {
                format!(
                    "SNV {}%, indel {}%",
                    report.min_af * 100.0,
                    report.min_af_indel * 100.0
                )
            } else {
                format!("{}%", report.min_af * 100.0)
            };
        notices.push((
            format!(
                "{} {} otherwise passing {} below the {floor} allele-fraction floor (LOW_AF)",
                style.info(),
                thousands(floored),
                if floored == 1 { "allele" } else { "alleles" }
            ),
            vec![format!(
                "SNV {}, indel {}. Counts by allele fraction: significant_calls_by_af in the audit.",
                s.af_bands.removed_by_floor_snv, s.af_bands.removed_by_floor_indel
            )],
        ));
    }
    if crate::noise_floor::crowded_below_one_percent(
        &s.af_bands,
        s.callable_reference_bases,
        report.min_af.min(report.min_af_indel),
    ) {
        // Placed first: this is the caveat that matters most for reading the table above.
        let n = s.af_bands.below_one_percent();
        let total = s.af_bands.total();
        let floor = report.min_af.min(report.min_af_indel);
        let state = if floor > 0.0 {
            format!("the allele-fraction floor is only {}%", floor * 100.0)
        } else {
            "no allele-fraction floor is set".to_owned()
        };
        notices.insert(
            0,
            (
                format!(
                    "{} {} of {} significant calls lie below 1% allele fraction ({:.1} per 10 kb); {state}",
                    style.warn(),
                    thousands(n),
                    thousands(total),
                    crate::noise_floor::per_10kb(n, s.callable_reference_bases)
                ),
                vec![
                    format!(
                        "A 1% floor (--min-af 0.01) would leave {} of them.",
                        thousands(total - n)
                    ),
                    "Calls this rare are mostly amplification, polymerase and sequencing errors; a single sample cannot separate them from real minor variants, for any caller.".to_owned(),
                    "Confirm with technical replicates (minorcall replicates) or a negative control; no noise-floor estimate is given because none tracked the true floor in testing.".to_owned(),
                ],
            ),
        );
    }
    if report.call_indels && s.slippage_like_indels > 0 {
        notices.push((
            format!(
                "{} {} of {} PASS indels look like polymerase slippage",
                style.info(),
                thousands(s.slippage_like_indels),
                thousands(s.indel_pass_alleles)
            ),
            vec![
                "One-base indels of the base of a homopolymer run of 3 or more, below 3% allele fraction; they recur at the same sites and are common in RT-PCR and amplicon data.".to_owned(),
                "Filter them with INFO/HRUN, for example: bcftools view -e 'INFO/HRUN>=3 && INFO/AF<0.03'. Indels are less validated than SNVs; --no-indels skips them.".to_owned(),
            ],
        ));
    }
    if !s.dropouts.is_empty() {
        let bases: u64 = s.dropouts.iter().map(|d| d.end - d.start + 1).sum();
        let shown: Vec<String> = s
            .dropouts
            .iter()
            .take(3)
            .map(|d| format!("{}:{}-{}", d.contig, d.start, d.end))
            .collect();
        let mut detail: Vec<String> = s
            .dropouts
            .iter()
            .take(8)
            .map(|d| {
                format!(
                    "{}:{}-{}: {}x of depth against {}x beside it",
                    d.contig,
                    d.start,
                    d.end,
                    thousands(u64::from(d.depth)),
                    thousands(u64::from(d.flank_depth))
                )
            })
            .collect();
        if s.dropouts.len() > 8 {
            detail.push(format!(
                "and {} more in the audit file.",
                s.dropouts.len() - 8
            ));
        }
        detail.push(
            "An allele in these stretches cannot be assessed: the few reads that span them may be of one lineage only (an amplicon that dropped out, a primer that failed to bind, a deletion).".to_owned(),
        );
        notices.push((
            format!(
                "{} {} {} of depth collapse inside covered sequence ({} bases): {}{}",
                style.warn(),
                s.dropouts.len(),
                if s.dropouts.len() == 1 {
                    "stretch"
                } else {
                    "stretches"
                },
                thousands(bases),
                shown.join(", "),
                if s.dropouts.len() > 3 { ", ..." } else { "" }
            ),
            detail,
        ));
    }
    if let Some(sens) = &s.sensitivity {
        let pct = |x: f64| {
            if x < 0.01 {
                format!("{:.2}%", x * 100.0)
            } else {
                format!("{:.1}%", x * 100.0)
            }
        };
        let share = |x: f64| format!("{:.0}%", x * 100.0);
        // Warn when depth or a filter, not the error test, is what stops low-fraction alleles.
        let user_filter_binds = sens.binding == "--min-alt-count"
            && sens.min_alt_count_limit > 1.2 * sens.error_test_limit;
        let limiting =
            sens.effective_limit > 0.05 || sens.detectable_5pct < 0.8 || user_filter_binds;
        let sampled = sens.site_limit_median > 0.0;
        let mut detail = Vec::new();
        if sampled {
            detail.push(format!(
                "At a sampled site, with its own expected errors and the sample's site-to-site variation, a true allele of {} has an 80% chance of enough alternate molecules to PASS (the median over sampled sites and alleles); at the harder tenth of them it needs {}.",
                pct(sens.site_limit_median),
                pct(sens.site_limit_p90)
            ));
        }
        detail.push(format!(
            "At the sample's mean error rate and the median depth the error test needs {} alternate molecules ({}); --min-alt-count {} needs {}{}.",
            sens.error_test_molecules,
            pct(sens.error_test_limit),
            sens.min_alt_count,
            pct(sens.min_alt_count_limit),
            if sens.min_af_floor > 0.0 {
                format!("; the --min-af floor is {}", pct(sens.min_af_floor))
            } else {
                String::new()
            }
        ));
        if user_filter_binds {
            detail.push(format!(
                "--min-alt-count {} raises the limit above what the error test alone would allow ({}).",
                sens.min_alt_count,
                pct(sens.error_test_limit)
            ));
        }
        detail.push(format!(
            "At {} of callable bases a true 1% allele has at least an 80% chance of enough alternate molecules to PASS; for a 2% allele, {}; for a 5% allele, {}.",
            share(sens.detectable_1pct),
            share(sens.detectable_2pct),
            share(sens.detectable_5pct)
        ));
        if sens.below_min_depth >= 0.005 {
            detail.push(format!(
                "{} of callable bases are below --min-depth {} (uncovered bases included) and cannot be called.",
                share(sens.below_min_depth),
                sens.min_depth
            ));
        }
        detail.push(
            "This counts sequencing error only; PCR and reverse-transcription errors are not in it, so a call above this limit can still be a library error."
                .to_owned(),
        );
        notices.push((
            format!(
                "{} SNV detection limit about {}{} at the median depth of {}x (set by the {})",
                if limiting { style.warn() } else { style.info() },
                pct(sens.effective_limit),
                if sampled {
                    format!(
                        " at a typical site, {} at the harder tenth",
                        pct(sens.site_limit_p90.max(sens.effective_limit))
                    )
                } else {
                    String::new()
                },
                thousands(u64::from(sens.median_depth)),
                sens.binding
            ),
            detail,
        ));
    }
    for (headline, detail) in &notices {
        out.push_str(&format!("  {headline}\n"));
        for line in detail.iter().filter(|_| report.detail) {
            out.push_str(&format!("    {}\n", style.dim(line)));
        }
    }
    if !notices.is_empty() {
        out.push('\n');
    }

    // Destination.
    let arrow = style.paint("36", style.glyph("→", "->"));
    let records = if report.emit_filtered {
        s.candidate_alleles + s.indel_candidate_alleles
    } else {
        s.pass_alleles + s.indel_pass_alleles
    };
    let what = if report.emit_filtered {
        "candidate records"
    } else {
        "PASS records"
    };
    let destination = report
        .output
        .map_or_else(|| "standard output".to_owned(), |p| p.display().to_string());
    out.push_str(&format!(
        "  {arrow} {}   {} {what}\n",
        style.bold(&destination),
        thousands(records)
    ));
    if let Some(audit) = report.audit {
        // Align under the destination: two spaces, the arrow, and one space.
        let indent = " ".repeat(3 + style.glyph("→", "->").chars().count());
        out.push_str(&format!(
            "{indent}{}\n",
            style.dim(&format!("audit: {}", audit.display()))
        ));
    }
    if let Some(log) = report.log.filter(|_| !report.detail) {
        let indent = " ".repeat(3 + style.glyph("→", "->").chars().count());
        out.push_str(&format!(
            "{indent}{}\n",
            style.dim(&format!(
                "notes explained in: {} (or --verbose)",
                log.display()
            ))
        ));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::IndelModelSummary;
    use std::path::PathBuf;

    fn summary() -> CallSummary {
        CallSummary {
            visited_sites: 29_808,
            candidate_alleles: 33_767,
            pass_alleles: 21,
            indel_candidate_alleles: 1_325,
            indel_pass_alleles: 60,
            skipped_quality_observations: 1_791,
            low_mapping_qualities: 1_791,
            indel_model: Some(IndelModelSummary {
                training_sites: 29_700,
                candidate_alleles: 1_402,
                skipped_long_events: 45,
                ..Default::default()
            }),
            ..Default::default()
        }
    }

    fn report<'a>(summary: &'a CallSummary, output: &'a Path) -> Report<'a> {
        Report {
            summary,
            long_reads: false,
            platform: "Illumina (short reads), from paired reads".to_owned(),
            provenance: Vec::new(),
            platform_notices: Vec::new(),
            hifi: false,
            hifi_legacy_indels: false,
            small_indels_held: false,
            small_indel_floors: (0.4, 0.4),
            primers_in_reads: None,
            log: None,
            detail: true,
            call_indels: true,
            emit_filtered: false,
            max_indel_len: 50,
            min_af: 0.0,
            min_af_indel: 0.0,
            output: Some(output),
            audit: Some(output),
            elapsed: Duration::from_secs(9),
        }
    }

    #[test]
    fn thousands_and_durations_are_compact() {
        assert_eq!(thousands(0), "0");
        assert_eq!(thousands(999), "999");
        assert_eq!(thousands(1_000), "1,000");
        assert_eq!(thousands(282_760), "282,760");
        assert_eq!(thousands(1_234_567_890), "1,234,567,890");
        assert_eq!(duration(Duration::from_secs(8)), "8s");
        assert_eq!(duration(Duration::from_secs(125)), "2m05s");
        assert_eq!(duration(Duration::from_secs(3780)), "1h03m");
    }

    #[test]
    fn plain_report_has_no_escapes_and_states_results() {
        let s = summary();
        let output = PathBuf::from("out.vcf");
        let text = render(&report(&s, &output), &Style::plain());
        assert!(!text.contains('\x1b'), "{text}");
        assert!(text.is_ascii(), "{text}");
        for expected in [
            "indel error rates learned from 29,700 sites (1,402 alleles to test)",
            "45 aligned indels longer than --max-indel-len (50)",
            "29,808 sites visited in 9s",
            "| indels |      1,325 |   60 |",
            "1,791 SNV observations skipped (1,791 low MAPQ)",
            "-> out.vcf   81 PASS records",
        ] {
            assert!(text.contains(expected), "missing {expected:?} in:\n{text}");
        }
    }

    #[test]
    fn default_report_has_no_floor_notice() {
        let s = summary();
        let output = PathBuf::from("out.vcf");
        let text = render(&report(&s, &output), &Style::plain());
        for absent in ["floor", "need confirming", "below 1%"] {
            assert!(!text.contains(absent), "{absent:?} in:\n{text}");
        }
    }

    #[test]
    fn floor_and_low_af_crowding_are_reported_plainly() {
        let mut s = summary();
        s.callable_reference_bases = 10_000;
        s.af_bands.snv[1] = 4;
        s.af_bands.removed_by_floor_snv = 7;
        let output = PathBuf::from("out.vcf");
        let mut r = report(&s, &output);
        r.min_af = 0.0025;
        r.min_af_indel = 0.005;
        let text = render(&r, &Style::plain());
        for expected in [
            "7 otherwise passing alleles below the SNV 0.25%, indel 0.5% allele-fraction floor (LOW_AF)",
            "need confirming",
            "every variant caller",
            "4 significant calls lie below 1% allele fraction (4.0 per 10 kb)",
            "none tracked the true floor",
        ] {
            assert!(text.contains(expected), "missing {expected:?} in:\n{text}");
        }
        let mut within = report(&s, &output);
        within.min_af = 0.01;
        within.min_af_indel = 0.01;
        let text = render(&within, &Style::plain());
        assert!(!text.contains("need confirming"), "{text}");
        assert!(!text.contains("lie below 1%"), "{text}");
    }

    #[test]
    fn rich_report_uses_color_and_box_drawing() {
        let s = summary();
        let output = PathBuf::from("out.vcf");
        let text = render(&report(&s, &output), &Style::rich());
        assert!(text.contains('\x1b') && text.contains('┌') && text.contains('✔'));
    }

    #[test]
    fn strand_filtering_is_reported() {
        let mut s = summary();
        let output = PathBuf::from("out.vcf");
        let quiet = render(&report(&s, &output), &Style::plain());
        assert!(!quiet.contains("Artefact filters"), "{quiet}");
        s.artifact_filtered.insert("STRAND_BIAS".to_owned(), 5);
        s.artifact_sole_filter.insert("STRAND_BIAS".to_owned(), 3);
        let text = render(&report(&s, &output), &Style::plain());
        assert!(
            text.contains("Artefact filters removed alleles: STRAND_BIAS 5 (3 only by it)"),
            "{text}"
        );
    }

    #[test]
    fn quiet_conditions_are_omitted_and_wording_agrees_with_counts() {
        let mut s = summary();
        s.skipped_quality_observations = 0;
        if let Some(m) = s.indel_model.as_mut() {
            m.skipped_long_events = 1;
        }
        let output = PathBuf::from("out.vcf");
        let mut r = report(&s, &output);
        r.emit_filtered = true;
        let text = render(&r, &Style::plain());
        let with_indels = s.clone();
        assert!(
            text.contains("1 aligned indel longer than --max-indel-len"),
            "{text}"
        );
        assert!(!text.contains("--keep-filtered"), "{text}");
        assert!(!text.contains("skipped"), "{text}");
        assert!(text.contains("35,092 candidate records"), "{text}");

        // With --no-indels there is no indel row, notice, or indel prepare line.
        let mut without = with_indels;
        without.indel_model = None;
        let mut r = report(&without, &output);
        r.call_indels = false;
        let text = render(&r, &Style::plain());
        assert!(!text.contains("indel"), "{text}");
    }

    #[test]
    fn snv_calibration_is_reported_and_flags_extreme_ratios() {
        let calibration = |ratio: f64| crate::SnvCalibrationSummary {
            training_sites: 29_735,
            excluded_variant_like_sites: 33,
            observations: 41_256_186,
            mismatches: 60_835,
            observed_over_nominal: ratio,
            calibrated_cells: 82,
            quality_rows: Vec::new(),
        };
        let output = PathBuf::from("out.vcf");
        let mut s = summary();
        s.snv_calibration = Some(calibration(1.44));
        let text = render(&report(&s, &output), &Style::plain());
        assert!(
            text.contains("SNV error rates learned from 29,735 sites"),
            "{text}"
        );
        assert!(text.contains("observed / nominal error 1.44"), "{text}");
        assert!(
            !text.contains("overconfident") && !text.contains("underconfident"),
            "{text}"
        );
        s.snv_calibration = Some(calibration(9.8));
        let text = render(&report(&s, &output), &Style::plain());
        assert!(
            text.contains("overconfident: 9.8x more errors than labelled"),
            "{text}"
        );
        s.snv_calibration = Some(calibration(0.25));
        let text = render(&report(&s, &output), &Style::plain());
        assert!(text.contains("underconfident: 4.0x fewer errors"), "{text}");
    }

    #[test]
    fn snv_context_model_is_reported() {
        let factor = |name, used| crate::FactorSummary {
            name,
            heldout_loglik_gain: 10.0,
            used,
            multiplier_min: 0.5,
            multiplier_max: 2.0,
        };
        let mut s = summary();
        s.snv_context_model = Some(crate::ContextSummary {
            folds: 5,
            block_bp: 1000,
            training_sites: 29_735,
            heldout_mismatches: 60_000,
            heldout_loglik_gain: 12_000.0,
            context_used: true,
            factors: vec![factor("trimer_alt", true), factor("strand_mate_alt", false)],
            site_mixing: crate::error_model::SiteMixing {
                phi: 0.346,
                excess: vec![(0.0, 0.99), (0.001, 0.01)],
                set_aside: 0.0004,
            },
            dispersion_sites: 47_000,
        });
        let text = render(&report(&s, &PathBuf::from("out.vcf")), &Style::plain());
        assert!(
            text.contains("SNV context model: 1 of 2 factors used; site error-rate variance 0.346; 0.04% of sites with an excess on 0.5% or more of molecules set aside as possible variants"),
            "{text}"
        );
    }

    #[test]
    fn live_line_reports_stage_position_and_running_counts() {
        let event = ProgressEvent {
            stage: Stage::Calling,
            completed_chunks: 8,
            total_chunks: 15,
            contig: "NC_045512.2",
            position: 16_000,
            pass_snvs: 4,
            pass_indels: 31,
        };
        let line = live_line(&event, Some(Duration::from_secs(4)), &Style::plain());
        for expected in ["53%", "NC_045512.2:16,000", "ETA 4s", "4 SNV 31 indel PASS"] {
            assert!(line.contains(expected), "{expected:?} in {line:?}");
        }
        assert!(live_line(&event, None, &Style::plain()).contains("ETA ..."));
    }

    #[test]
    fn hifi_report_warns_only_for_legacy_pacbio_indels() {
        let s = summary();
        let output = PathBuf::from("out.vcf");
        let mut clean = report(&s, &output);
        clean.hifi = true;
        clean.long_reads = true;
        clean.hifi_legacy_indels = false;
        let clean_text = render(&clean, &Style::plain());
        assert!(!clean_text.contains("unvalidated"), "{clean_text}");
        assert!(!clean_text.contains("legacy CCS/CLR"), "{clean_text}");

        let mut legacy = report(&s, &output);
        legacy.hifi = true;
        legacy.long_reads = true;
        legacy.hifi_legacy_indels = true;
        let legacy_text = render(&legacy, &Style::plain());
        assert!(legacy_text.contains("legacy CCS/CLR"), "{legacy_text}");
    }

    #[test]
    fn depth_capping_is_reported() {
        let mut s = summary();
        s.depth_capping = Some(crate::DepthCapSummary {
            cap: 100_000,
            peak_raw_depth: 980_388,
            capped_bins: 40,
        });
        let text = render(&report(&s, &PathBuf::from("out.vcf")), &Style::plain());
        assert!(
            text.contains("Depth capped at 100,000x in regions reaching 980,388x"),
            "{text}"
        );
    }
}
