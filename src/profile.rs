//! Goal-based calibration profiles.
//!
//! A profile is a documented bundle of settings validated on data, not a
//! different model: the statistical model is always the same; the profile
//! states the lowest allele fraction the user cares about. Explicit flags
//! always override the profile.

use anyhow::{bail, Result};

/// Allele-fraction floors applied through the `LOW_AF` filter.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Floors {
    pub snv: f64,
    pub indel: f64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Profile {
    /// Consensus-level changes and transmission: variants of 5% or more.
    Surveillance,
    /// Within-host minor variants of 1% or more.
    WithinHost,
    /// Variants down to 0.25% (indels 0.5%); needs replicates or a control.
    UltraLow,
}

impl Profile {
    pub fn name(self) -> &'static str {
        match self {
            Profile::Surveillance => "surveillance",
            Profile::WithinHost => "within-host",
            Profile::UltraLow => "ultra-low",
        }
    }

    pub fn floors(self) -> Floors {
        match self {
            Profile::Surveillance => Floors {
                snv: 0.05,
                indel: 0.05,
            },
            Profile::WithinHost => Floors {
                snv: 0.01,
                indel: 0.01,
            },
            Profile::UltraLow => Floors {
                snv: 0.0025,
                indel: 0.005,
            },
        }
    }

    /// One line for the terminal report.
    pub fn description(self) -> String {
        let f = self.floors();
        if (f.snv - f.indel).abs() < f64::EPSILON {
            format!(
                "calls need an allele fraction of at least {}",
                percent(f.snv)
            )
        } else {
            format!(
                "SNV calls need an allele fraction of at least {}, indels {}",
                percent(f.snv),
                percent(f.indel)
            )
        }
    }

    /// Plain statement of what the profile cannot deliver, if anything.
    pub fn caution(self) -> Option<&'static str> {
        match self {
            Profile::UltraLow => Some(
                "Single-sample calls at this floor include recurrent site-specific artefacts \
                 (RT-PCR, polymerase and sequencing hotspots at a constant 0.2-0.9%). They look like \
                 real minor variants in any one sample, for every variant caller. Confirm them with \
                 replicate libraries or a negative-control sample before relying on them.",
            ),
            _ => None,
        }
    }
}

fn percent(fraction: f64) -> String {
    format!("{}%", fraction * 100.0)
}

/// Combine a profile with explicit flags. `--min-af` overrides the profile for
/// SNVs and, unless `--min-af-indel` is also given, for indels too.
pub fn resolve_floors(
    profile: Option<Profile>,
    min_af: Option<f64>,
    min_af_indel: Option<f64>,
) -> Floors {
    let base = profile.map_or(
        Floors {
            snv: 0.0,
            indel: 0.0,
        },
        Profile::floors,
    );
    let snv = min_af.unwrap_or(base.snv);
    let indel = min_af_indel.unwrap_or(if min_af.is_some() { snv } else { base.indel });
    Floors { snv, indel }
}

/// A floor is a fraction in [0, 1).
pub fn validate_floor(name: &str, value: f64) -> Result<()> {
    if !value.is_finite() || !(0.0..1.0).contains(&value) {
        bail!("{name} must be a fraction in [0, 1), for example 0.01 for 1%");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn no_profile_no_flags_means_no_floor() {
        assert_eq!(
            resolve_floors(None, None, None),
            Floors {
                snv: 0.0,
                indel: 0.0
            }
        );
    }

    #[test]
    fn profiles_set_documented_floors() {
        assert_eq!(
            resolve_floors(Some(Profile::Surveillance), None, None),
            Floors {
                snv: 0.05,
                indel: 0.05
            }
        );
        assert_eq!(
            resolve_floors(Some(Profile::WithinHost), None, None),
            Floors {
                snv: 0.01,
                indel: 0.01
            }
        );
        assert_eq!(
            resolve_floors(Some(Profile::UltraLow), None, None),
            Floors {
                snv: 0.0025,
                indel: 0.005
            }
        );
    }

    #[test]
    fn explicit_flags_override_the_profile() {
        let f = resolve_floors(Some(Profile::UltraLow), Some(0.001), None);
        assert_eq!(
            f,
            Floors {
                snv: 0.001,
                indel: 0.001
            }
        );
        let f = resolve_floors(Some(Profile::WithinHost), None, Some(0.03));
        assert_eq!(
            f,
            Floors {
                snv: 0.01,
                indel: 0.03
            }
        );
        let f = resolve_floors(Some(Profile::Surveillance), Some(0.0), None);
        assert_eq!(
            f,
            Floors {
                snv: 0.0,
                indel: 0.0
            }
        );
    }

    #[test]
    fn only_ultra_low_carries_a_caution_and_it_is_not_caller_specific() {
        assert!(Profile::Surveillance.caution().is_none());
        assert!(Profile::WithinHost.caution().is_none());
        let text = Profile::UltraLow.caution().unwrap();
        assert!(text.contains("every variant caller"));
        assert!(text.contains("replicate"));
    }

    #[test]
    fn floor_validation() {
        assert!(validate_floor("--min-af", 0.0).is_ok());
        assert!(validate_floor("--min-af", 0.02).is_ok());
        assert!(validate_floor("--min-af", 1.0).is_err());
        assert!(validate_floor("--min-af", -0.1).is_err());
        assert!(validate_floor("--min-af", f64::NAN).is_err());
    }

    #[test]
    fn description_mentions_the_floor() {
        assert!(Profile::WithinHost.description().contains("1%"));
        assert!(Profile::UltraLow.description().contains("0.25%"));
        assert!(Profile::UltraLow.description().contains("0.5%"));
    }
}
