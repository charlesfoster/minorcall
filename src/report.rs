//! Terminal presentation of a `call` run. Everything here renders strings from
//! counters already kept in [`CallSummary`], so the screen cannot disagree with
//! the audit JSON. Callers decide where to print and whether to print at all.

use crate::{CallSummary, LongIndelPolicy, ProgressEvent, Stage};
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

    fn ok(&self) -> String {
        self.paint("32", self.glyph("✔", "ok"))
    }

    fn warn(&self) -> String {
        self.paint("33", self.glyph("⚠", "!"))
    }

    fn info(&self) -> String {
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

/// Share of eligible molecules above which an uncalled event is a warning.
const ABSTAINED_NOTICE_SHARE: f64 = 0.01;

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
        Stage::CalibratingIndelQualities => {
            format!("{}  calibrating BI/BD indel qualities...", label("Prepare"))
        }
        Stage::AligningReads => format!(
            "{}  computing ai/ad alignment qualities...",
            label("Prepare")
        ),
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
    pub call_indels: bool,
    pub emit_filtered: bool,
    pub max_indel_len: usize,
    pub max_aligned_event: usize,
    pub long_indels: LongIndelPolicy,
    pub profile: Option<crate::profile::Profile>,
    /// Allele-fraction floors in force (0 = off).
    pub min_af: f64,
    pub min_af_indel: f64,
    /// `None` when the VCF streams to standard output.
    pub output: Option<&'a Path>,
    pub audit: Option<&'a Path>,
    pub elapsed: Duration,
}

fn table(rows: &[[String; 4]], style: &Style) -> String {
    let header = ["", "candidates", "PASS", "review"];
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
pub fn render(report: &Report<'_>, style: &Style) -> String {
    let s = report.summary;
    let label = |text: &str| style.dim(&format!("{text:<8}"));
    let cont = " ".repeat(8);
    let mut out = String::new();

    // Preparation steps actually taken, one line each.
    let mut prepare: Vec<String> = Vec::new();
    if let Some(c) = &s.auto_indel_calibration {
        prepare.push(format!(
            "{} BI/BD calibrated: {} BI + {} BD tags written ({} training loci)",
            style.ok(),
            thousands(c.bi_added),
            thousands(c.bd_added),
            thousands(c.training_loci)
        ));
    }
    if let Some(a) = &s.auto_alignment_preparation {
        let mut tags = Vec::new();
        if a.lb_added > 0 {
            tags.push(format!("{} lb", thousands(a.lb_added)));
        }
        tags.push(format!("{} ai", thousands(a.ai_added)));
        tags.push(format!("{} ad", thousands(a.ad_added)));
        prepare.push(format!(
            "{} alignment qualities added: {} tags across {} reads",
            style.ok(),
            tags.join(" + "),
            thousands(a.records_written)
        ));
        if a.unsupported_indel_records > 0 {
            prepare.push(format!(
                "{} {} {} an indel longer than {} bp (no ai/ad){}",
                style.warn(),
                plural(a.unsupported_indel_records, "read", "reads"),
                if a.unsupported_indel_records == 1 {
                    "has"
                } else {
                    "have"
                },
                report.max_aligned_event,
                if report.max_aligned_event >= report.max_indel_len {
                    ": longer than --max-indel-len, so not called"
                } else if report.long_indels == LongIndelPolicy::Off {
                    ": those events cannot be called"
                } else {
                    ": scored from CIGAR evidence only"
                }
            ));
        }
    }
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
            "{} SNV context model: {used} of {} factors used, site dispersion {:.2}",
            style.ok(),
            m.factors.len(),
            m.dispersion
        ));
    }
    if prepare.is_empty()
        && report.call_indels
        && s.missing_indel_qualities == 0
        && s.missing_indel_alignment_qualities == 0
    {
        prepare.push(format!(
            "{} indel qualities (BI/BD, ai/ad) already present",
            style.ok()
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
    let dash = "-".to_owned();
    let count = |n: u64| if n == 0 { dash.clone() } else { thousands(n) };
    let mut rows = vec![[
        "SNVs".to_owned(),
        thousands(s.candidate_alleles),
        thousands(s.pass_alleles),
        dash.clone(),
    ]];
    if report.call_indels {
        rows.push([
            "indels".to_owned(),
            thousands(s.indel_candidate_alleles),
            thousands(s.indel_pass_alleles),
            count(s.incomplete_indel_alleles + s.cigar_only_review_alleles),
        ]);
    }
    out.push_str(&table(&rows, style));
    out.push('\n');

    // Notices: each says what happened, what it means, and where to look.
    let mut notices: Vec<(String, Vec<String>)> = Vec::new();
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
                "Use --disable-linkage-rescue to turn this off.".to_owned(),
            ],
        ));
    }
    if report.call_indels && s.incomplete_indel_alleles > 0 {
        notices.push((
            format!(
                "{} {} flagged INDEL_QUALITY_INCOMPLETE",
                style.warn(),
                plural(s.incomplete_indel_alleles, "indel allele", "indel alleles")
            ),
            vec![
                "Excluded molecules could change whether they pass.".to_owned(),
                if report.emit_filtered {
                    "See UNSCORED in INFO and the audit JSON.".to_owned()
                } else {
                    "Not in the VCF unless --no-default-filter; see UNSCORED in INFO.".to_owned()
                },
            ],
        ));
    }
    let mut note = |glyph: String, headline: String, detail: Vec<String>| {
        notices.push((format!("{glyph} {headline}"), detail));
    };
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
            format!("Strand filter removed alleles: {}", parts.join(", ")),
            vec![if report.emit_filtered {
                "See SOR, SBP, SAF and SAR in INFO.".to_owned()
            } else {
                "Not in the VCF unless --no-default-filter; see SOR, SBP, SAF and SAR in INFO."
                    .to_owned()
            }],
        );
    }
    if report.call_indels
        && (s.missing_indel_qualities > 0 || s.missing_indel_alignment_qualities > 0)
    {
        let mut lacking = Vec::new();
        if s.missing_indel_qualities > 0 {
            lacking.push(format!(
                "{} lacked BI/BD",
                thousands(s.missing_indel_qualities)
            ));
        }
        if s.missing_indel_alignment_qualities > 0 {
            lacking.push(format!(
                "{} lacked ai/ad",
                thousands(s.missing_indel_alignment_qualities)
            ));
        }
        note(
            style.warn(),
            format!("Indel observations: {}", lacking.join(", ")),
            vec!["Those molecules are excluded from DP/AD/AF.".to_owned()],
        );
    }
    if report.call_indels && s.skipped_long_indels > 0 {
        note(
            style.warn(),
            format!(
                "{} longer than --max-indel-len ({})",
                plural(s.skipped_long_indels, "observation", "observations"),
                report.max_indel_len
            ),
            vec!["Excluded from DP/AD/AF; raise the limit to score them.".to_owned()],
        );
    }
    if report.call_indels && s.cigar_only_indel_alleles > 0 {
        let (headline_tail, detail) = match report.long_indels {
            LongIndelPolicy::Pass => (
                "and may PASS (--long-indels pass)",
                "MIAQ is missing for them; the error test ignores alignment uncertainty."
                    .to_owned(),
            ),
            _ => (
                "and filtered NO_ALIGNMENT_QUALITY",
                format!(
                    "{} with no other failing filter. The error test ignores alignment uncertainty.",
                    thousands(s.cigar_only_review_alleles)
                ),
            ),
        };
        note(
            style.warn(),
            format!(
                "{} longer than {} bp scored without alignment quality {headline_tail}",
                plural(s.cigar_only_indel_alleles, "indel allele", "indel alleles"),
                report.max_aligned_event
            ),
            vec![detail],
        );
    }
    if report.call_indels && !s.abstained_indel_events.is_empty() {
        let share = |e: &crate::AbstainedIndelEvent| {
            e.molecules as f64 / e.eligible_molecules.max(1) as f64
        };
        let material: Vec<_> = s
            .abstained_indel_events
            .iter()
            .filter(|e| e.molecules >= 3 && share(e) >= ABSTAINED_NOTICE_SHARE)
            .collect();
        let total = s.abstained_indel_events.len() as u64 + s.abstained_indel_events_omitted;
        if let Some(largest) = material.iter().max_by(|a, b| share(a).total_cmp(&share(b))) {
            note(
                style.warn(),
                format!(
                    "{} uncalled because their molecules could not be scored, each >= {:.0}% of eligible depth",
                    plural(material.len() as u64, "indel event is", "indel events are"),
                    ABSTAINED_NOTICE_SHARE * 100.0
                ),
                vec![format!(
                    "Largest: {} {} bp at {}:{} ({} of {} molecules, {}). See abstained_indel_events in the audit.",
                    largest.kind,
                    largest.length,
                    largest.contig,
                    thousands(largest.anchor),
                    thousands(largest.molecules),
                    thousands(largest.eligible_molecules),
                    largest.reason
                )],
            );
        } else {
            note(
                style.info(),
                format!(
                    "{} seen only in molecules that could not be scored (each < {:.0}% of depth)",
                    plural(total, "indel event", "indel events"),
                    ABSTAINED_NOTICE_SHARE * 100.0
                ),
                vec!["Listed in abstained_indel_events in the audit.".to_owned()],
            );
        }
    }
    if report.call_indels && s.ambiguous_indel_alleles > 0 {
        note(
            style.info(),
            format!(
                "{} filtered ALIGNMENT_AMBIGUITY",
                plural(s.ambiguous_indel_alleles, "indel allele", "indel alleles")
            ),
            vec!["The same normalized indel appeared at several raw anchors.".to_owned()],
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
    if let Some(profile) = report.profile {
        notices.push((
            format!(
                "{} Profile {}: {}",
                style.info(),
                profile.name(),
                profile.description()
            ),
            vec![
                "Same statistical model; the profile only sets the allele-fraction floor (LOW_AF)."
                    .to_owned(),
            ],
        ));
        if let Some(caution) = profile.caution() {
            notices.push((
                format!(
                    "{} Ultra-low-frequency calls from one sample need confirming",
                    style.warn()
                ),
                vec![caution.to_owned()],
            ));
        }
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
                        "A 1% floor (--min-af 0.01, or --profile within-host) would leave {} of them.",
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
        let limiting = sens.effective_limit > 0.05 || sens.detectable_5pct < 0.8 || user_filter_binds;
        let mut detail = vec![format!(
            "At the median depth the error test needs {} alternate molecules ({}); --min-alt-count {} needs {}{}.",
            sens.error_test_molecules,
            pct(sens.error_test_limit),
            sens.min_alt_count,
            pct(sens.min_alt_count_limit),
            if sens.min_af_floor > 0.0 {
                format!("; the --min-af floor is {}", pct(sens.min_af_floor))
            } else {
                String::new()
            }
        )];
        if user_filter_binds {
            detail.push(format!(
                "--min-alt-count {} raises the limit above what the error test alone would allow ({}).",
                sens.min_alt_count,
                pct(sens.error_test_limit)
            ));
        }
        detail.push(format!(
            "At {} of callable bases a true 1% allele has at least an 80% chance of enough alternate molecules to PASS; for a 5% allele, {}.",
            share(sens.detectable_1pct),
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
                "{} SNV detection limit about {} at the median depth of {}x (set by the {})",
                if limiting { style.warn() } else { style.info() },
                pct(sens.effective_limit),
                thousands(u64::from(sens.median_depth)),
                sens.binding
            ),
            detail,
        ));
    }
    for (headline, detail) in &notices {
        out.push_str(&format!("  {headline}\n"));
        for line in detail {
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
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alignment_prep::AlignmentPrepSummary;
    use std::path::PathBuf;

    fn summary() -> CallSummary {
        CallSummary {
            visited_sites: 29_808,
            candidate_alleles: 33_767,
            pass_alleles: 21,
            indel_candidate_alleles: 1_325,
            indel_pass_alleles: 60,
            incomplete_indel_alleles: 3,
            missing_indel_alignment_qualities: 43,
            skipped_quality_observations: 1_791,
            low_mapping_qualities: 1_791,
            auto_alignment_preparation: Some(AlignmentPrepSummary {
                records_written: 282_760,
                ai_added: 1_541,
                ad_added: 2_315,
                unsupported_indel_records: 45,
                ..Default::default()
            }),
            ..Default::default()
        }
    }

    fn report<'a>(summary: &'a CallSummary, output: &'a Path) -> Report<'a> {
        Report {
            summary,
            call_indels: true,
            emit_filtered: false,
            max_indel_len: 50,
            max_aligned_event: 16,
            long_indels: LongIndelPolicy::Label,
            profile: None,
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
            "1,541 ai + 2,315 ad tags across 282,760 reads",
            "45 reads have an indel longer than 16 bp (no ai/ad): scored from CIGAR evidence only",
            "29,808 sites visited in 9s",
            "| indels |      1,325 |   60 |      3 |",
            "3 indel alleles flagged INDEL_QUALITY_INCOMPLETE",
            "Not in the VCF unless --no-default-filter",
            "Indel observations: 43 lacked ai/ad",
            "1,791 SNV observations skipped (1,791 low MAPQ)",
            "-> out.vcf   81 PASS records",
        ] {
            assert!(text.contains(expected), "missing {expected:?} in:\n{text}");
        }
    }

    #[test]
    fn default_report_has_no_floor_or_profile_notice() {
        let s = summary();
        let output = PathBuf::from("out.vcf");
        let text = render(&report(&s, &output), &Style::plain());
        for absent in ["floor", "Profile", "below 1%"] {
            assert!(!text.contains(absent), "{absent:?} in:\n{text}");
        }
    }

    #[test]
    fn floor_profile_and_low_af_crowding_are_reported_plainly() {
        let mut s = summary();
        s.callable_reference_bases = 10_000;
        s.af_bands.snv[1] = 4;
        s.af_bands.removed_by_floor_snv = 7;
        let output = PathBuf::from("out.vcf");
        let mut r = report(&s, &output);
        r.profile = Some(crate::profile::Profile::UltraLow);
        r.min_af = 0.0025;
        r.min_af_indel = 0.005;
        let text = render(&r, &Style::plain());
        for expected in [
            "Profile ultra-low",
            "7 otherwise passing alleles below the SNV 0.25%, indel 0.5% allele-fraction floor (LOW_AF)",
            "need confirming",
            "every variant caller",
            "4 significant calls lie below 1% allele fraction (4.0 per 10 kb)",
            "none tracked the true floor",
        ] {
            assert!(text.contains(expected), "missing {expected:?} in:\n{text}");
        }
        let mut within = report(&s, &output);
        within.profile = Some(crate::profile::Profile::WithinHost);
        within.min_af = 0.01;
        within.min_af_indel = 0.01;
        let text = render(&within, &Style::plain());
        assert!(text.contains("Profile within-host"), "{text}");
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
        assert!(!quiet.contains("Strand filter"), "{quiet}");
        s.artifact_filtered.insert("STRAND_BIAS".to_owned(), 5);
        s.artifact_sole_filter.insert("STRAND_BIAS".to_owned(), 3);
        let text = render(&report(&s, &output), &Style::plain());
        assert!(
            text.contains("Strand filter removed alleles: STRAND_BIAS 5 (3 only by it)"),
            "{text}"
        );
    }

    #[test]
    fn quiet_conditions_are_omitted_and_wording_agrees_with_counts() {
        let mut s = summary();
        s.incomplete_indel_alleles = 1;
        s.missing_indel_alignment_qualities = 0;
        s.skipped_quality_observations = 0;
        if let Some(a) = s.auto_alignment_preparation.as_mut() {
            a.unsupported_indel_records = 1;
        }
        let output = PathBuf::from("out.vcf");
        let mut r = report(&s, &output);
        r.emit_filtered = true;
        let text = render(&r, &Style::plain());
        let with_indels = s.clone();
        assert!(text.contains("1 indel allele flagged"), "{text}");
        assert!(
            text.contains("1 read has an indel longer than 16 bp (no ai/ad)"),
            "{text}"
        );
        assert!(!text.contains("--no-default-filter"), "{text}");
        assert!(!text.contains("skipped"), "{text}");
        assert!(text.contains("35,092 candidate records"), "{text}");

        // With --no-indels there is no indel row, notice, or prepare line.
        let mut without = with_indels;
        without.auto_alignment_preparation = None;
        let mut r = report(&without, &output);
        r.call_indels = false;
        let text = render(&r, &Style::plain());
        assert!(
            !text.contains("indels") && !text.contains("INDEL_QUALITY"),
            "{text}"
        );
        assert!(!text.contains("Prepare"), "{text}");
    }

    #[test]
    fn events_beyond_max_indel_len_are_not_described_as_scored() {
        let s = summary();
        let output = PathBuf::from("out.vcf");
        let mut r = report(&s, &output);
        r.max_aligned_event = 50;
        let text = render(&r, &Style::plain());
        assert!(
            text.contains(
                "longer than 50 bp (no ai/ad): longer than --max-indel-len, so not called"
            ),
            "{text}"
        );
        assert!(!text.contains("scored from CIGAR evidence only"), "{text}");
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
            dispersion: 0.24,
            dispersion_sites: 47_000,
        });
        let text = render(&report(&s, &PathBuf::from("out.vcf")), &Style::plain());
        assert!(
            text.contains("SNV context model: 1 of 2 factors used, site dispersion 0.24"),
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
}
