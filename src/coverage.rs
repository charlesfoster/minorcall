//! Stretches inside covered regions where the depth collapses: amplicon dropout, a primer that
//! fails to bind, or a deletion in the sample. An allele there cannot be assessed, and the few
//! reads that remain may be a different population from the ones around it.

use serde::Serialize;

/// Shortest run of low-depth bases that is reported.
const MIN_LENGTH: usize = 20;
/// A base is low when its depth is under this share of the sample's median depth.
const LOW_SHARE: f64 = 0.01;
/// Both flanks must reach this share of the median depth, so the stretch lies inside covered
/// sequence and not at the end of a genome or an uncovered part of a sparse panel.
const FLANK_SHARE: f64 = 0.1;
/// How far each flank reaches.
const FLANK: usize = 50;

#[derive(Clone, Debug, Serialize)]
pub struct Dropout {
    pub contig: String,
    /// One-based first and last base.
    pub start: u64,
    pub end: u64,
    /// Median depth in the stretch and in the two flanks together.
    pub depth: u32,
    pub flank_depth: u32,
}

fn median(values: &mut [u32]) -> u32 {
    if values.is_empty() {
        return 0;
    }
    values.sort_unstable();
    values[values.len() / 2]
}

/// The dropouts of every contig, from its depth at each position (`names` gives the contig of each
/// array). The median depth is taken over the bases that reach `min_depth`.
pub(crate) fn dropouts(depths: &[Vec<u32>], names: &[&str], min_depth: usize) -> Vec<Dropout> {
    let mut covered: Vec<u32> = depths
        .iter()
        .flatten()
        .copied()
        .filter(|&d| d as usize >= min_depth)
        .collect();
    let overall = median(&mut covered);
    if overall == 0 {
        return Vec::new();
    }
    let low = (LOW_SHARE * f64::from(overall)).max(1.0);
    let flank_min = FLANK_SHARE * f64::from(overall);
    let mut found = Vec::new();
    for (depth, name) in depths.iter().zip(names) {
        let mut i = 0;
        while i < depth.len() {
            if f64::from(depth[i]) >= low {
                i += 1;
                continue;
            }
            let start = i;
            while i < depth.len() && f64::from(depth[i]) < low {
                i += 1;
            }
            if i - start < MIN_LENGTH || start < FLANK || i + FLANK > depth.len() {
                continue;
            }
            let mut left = depth[start - FLANK..start].to_vec();
            let mut right = depth[i..i + FLANK].to_vec();
            let (left, right) = (median(&mut left), median(&mut right));
            if f64::from(left) < flank_min || f64::from(right) < flank_min {
                continue;
            }
            found.push(Dropout {
                contig: (*name).to_owned(),
                start: start as u64 + 1,
                end: i as u64,
                depth: median(&mut depth[start..i].to_vec()),
                flank_depth: left.min(right),
            });
        }
    }
    found
}
