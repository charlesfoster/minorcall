//! Allele-fraction floor and a single-sample noise report.
//!
//! A truth-free per-sample "noise floor" estimate was evaluated and rejected:
//! counting significant calls per allele-fraction band cannot tell genuine
//! low-frequency variants from recurrent site-specific artefacts (RT-PCR,
//! polymerase and sequencing hotspots at a constant 0.2-0.9%), so any estimate
//! built from one sample's own calls over-estimates the floor when the sample
//! is genuinely diverse and lowered F1 when applied automatically (see
//! docs/dev_validation.md). What a single sample can honestly provide is the
//! counts of significant calls by allele fraction, which this module keeps, and
//! the `LOW_AF` filter that applies the floor the user chose.

use serde::Serialize;

/// Upper edges of the allele-fraction bands; the last band is open.
pub const BAND_EDGES: [f64; 5] = [0.0025, 0.005, 0.01, 0.02, 0.05];
pub const BAND_LABELS: [&str; 6] = ["<0.25%", "0.25-0.5%", "0.5-1%", "1-2%", "2-5%", ">=5%"];
/// Bands entirely below 1% allele fraction.
const BELOW_ONE_PERCENT: usize = 3;
/// Significant calls below 1% AF per 10 kb of callable genome that trigger the
/// low-frequency notice.
pub const CROWDED_PER_10KB: f64 = 1.0;
/// Fewest such calls for the notice, so a single call in a tiny genome is quiet.
const CROWDED_MIN_CALLS: u64 = 3;

/// Calls that pass every filter except the allele-fraction floor, by band, and
/// how many the floor removed.
#[derive(Clone, Debug, Default, Eq, PartialEq, Serialize)]
pub struct AfBands {
    pub snv: [u64; 6],
    pub indel: [u64; 6],
    pub removed_by_floor_snv: u64,
    pub removed_by_floor_indel: u64,
}

pub fn band_index(af: f64) -> usize {
    BAND_EDGES.iter().position(|&edge| af < edge).unwrap_or(5)
}

impl AfBands {
    /// Called once per candidate allele with its filters so far. Counts it when
    /// it would otherwise PASS, then adds `LOW_AF` when its allele fraction is
    /// below `floor` (0 disables the floor and never changes the filters).
    pub fn observe(
        &mut self,
        indel: bool,
        filters: &mut Vec<&'static str>,
        count: usize,
        depth: usize,
        floor: f64,
    ) {
        if depth == 0 {
            return;
        }
        let af = count as f64 / depth as f64;
        let would_pass = filters.is_empty();
        if would_pass {
            let bands = if indel {
                &mut self.indel
            } else {
                &mut self.snv
            };
            bands[band_index(af)] += 1;
        }
        if floor > 0.0 && af < floor {
            filters.push("LOW_AF");
            if would_pass {
                if indel {
                    self.removed_by_floor_indel += 1;
                } else {
                    self.removed_by_floor_snv += 1;
                }
            }
        }
    }

    pub fn absorb(&mut self, other: &Self) {
        for i in 0..6 {
            self.snv[i] += other.snv[i];
            self.indel[i] += other.indel[i];
        }
        self.removed_by_floor_snv += other.removed_by_floor_snv;
        self.removed_by_floor_indel += other.removed_by_floor_indel;
    }

    /// SNVs and indels in all bands that passed every other filter.
    pub fn total(&self) -> u64 {
        self.snv.iter().sum::<u64>() + self.indel.iter().sum::<u64>()
    }

    /// SNVs and indels below 1% allele fraction that passed every other filter.
    pub fn below_one_percent(&self) -> u64 {
        self.snv[..BELOW_ONE_PERCENT].iter().sum::<u64>()
            + self.indel[..BELOW_ONE_PERCENT].iter().sum::<u64>()
    }
}

pub fn per_10kb(count: u64, callable_bases: u64) -> f64 {
    if callable_bases == 0 {
        0.0
    } else {
        count as f64 * 10_000.0 / callable_bases as f64
    }
}

/// True when enough significant calls sit below 1% AF to warrant the notice.
pub fn crowded_below_one_percent(bands: &AfBands, callable_bases: u64, min_af: f64) -> bool {
    // A floor of 1% or more has already removed every such call.
    if min_af >= BAND_EDGES[BELOW_ONE_PERCENT - 1] {
        return false;
    }
    let n = bands.below_one_percent();
    n >= CROWDED_MIN_CALLS && per_10kb(n, callable_bases) >= CROWDED_PER_10KB
}

pub fn audit_json(
    bands: &AfBands,
    callable_bases: u64,
    floor_snv: f64,
    floor_indel: f64,
) -> serde_json::Value {
    let rows = |counts: &[u64; 6]| -> serde_json::Value {
        let mut map = serde_json::Map::new();
        for (label, n) in BAND_LABELS.iter().zip(counts) {
            map.insert(
                (*label).to_owned(),
                serde_json::json!({"alleles": n, "per_10kb": per_10kb(*n, callable_bases)}),
            );
        }
        map.into()
    };
    serde_json::json!({
        "definition": "alleles that pass every filter except LOW_AF, by allele fraction; a single sample cannot separate genuine low-frequency variants from recurrent site-specific artefacts",
        "min_af_snv": floor_snv,
        "min_af_indel": floor_indel,
        "snv": rows(&bands.snv),
        "indel": rows(&bands.indel),
        "below_1pct_per_10kb": per_10kb(bands.below_one_percent(), callable_bases),
        "removed_by_min_af": {"snv": bands.removed_by_floor_snv, "indel": bands.removed_by_floor_indel},
        "noise_floor_estimate": null,
        "noise_floor_note": "no truth-free estimator tracked the empirical floor; see docs/dev_validation.md",
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bands_follow_the_edges() {
        assert_eq!(band_index(0.0), 0);
        assert_eq!(band_index(0.002), 0);
        assert_eq!(band_index(0.0025), 1);
        assert_eq!(band_index(0.0099), 2);
        assert_eq!(band_index(0.01), 3);
        assert_eq!(band_index(0.049), 4);
        assert_eq!(band_index(0.05), 5);
        assert_eq!(band_index(1.0), 5);
    }

    #[test]
    fn zero_floor_never_touches_filters() {
        let mut bands = AfBands::default();
        let mut filters: Vec<&'static str> = Vec::new();
        bands.observe(false, &mut filters, 1, 1000, 0.0);
        assert!(filters.is_empty());
        assert_eq!(bands.snv[0], 1);
        assert_eq!(bands.removed_by_floor_snv, 0);
    }

    #[test]
    fn floor_adds_low_af_below_and_not_at_the_floor() {
        let mut bands = AfBands::default();
        let mut below = Vec::new();
        bands.observe(false, &mut below, 9, 1000, 0.01);
        assert_eq!(below, vec!["LOW_AF"]);
        let mut at = Vec::new();
        bands.observe(false, &mut at, 10, 1000, 0.01);
        assert!(at.is_empty());
        assert_eq!(bands.removed_by_floor_snv, 1);
        assert_eq!(bands.snv[2] + bands.snv[3], 2);
    }

    #[test]
    fn only_alleles_that_would_pass_are_counted() {
        let mut bands = AfBands::default();
        let mut filters = vec!["ERROR_TEST"];
        bands.observe(true, &mut filters, 1, 1000, 0.01);
        assert_eq!(filters, vec!["ERROR_TEST", "LOW_AF"]);
        assert_eq!(bands.indel, [0; 6]);
        assert_eq!(bands.removed_by_floor_indel, 0);
    }

    #[test]
    fn crowded_notice_needs_density_and_count_and_no_high_floor() {
        let mut bands = AfBands::default();
        bands.snv[1] = 5;
        assert!(crowded_below_one_percent(&bands, 10_000, 0.0));
        assert!(!crowded_below_one_percent(&bands, 1_000_000, 0.0));
        assert!(!crowded_below_one_percent(&bands, 10_000, 0.01));
        bands.snv[1] = 2;
        assert!(!crowded_below_one_percent(&bands, 1_000, 0.0));
    }

    #[test]
    fn absorb_adds_counts() {
        let mut a = AfBands::default();
        let mut b = AfBands::default();
        a.snv[2] = 1;
        b.snv[2] = 2;
        b.removed_by_floor_indel = 4;
        a.absorb(&b);
        assert_eq!(a.snv[2], 3);
        assert_eq!(a.removed_by_floor_indel, 4);
    }
}
