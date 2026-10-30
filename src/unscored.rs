//! Molecules whose indel evidence could not be scored.

use crate::indel;
use rust_htslib::bam::record::Record;

/// What an alignment shows at an indel anchor when its evidence cannot be scored.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Shown {
    Reference,
    Event(indel::Event),
    /// Longer than --max-indel-len, so never equal to a candidate allele.
    Other {
        deletion: bool,
        len: usize,
    },
    /// Not expressible as an ACGT allele; could be any allele.
    Unknown,
}

impl Shown {
    pub(crate) fn of(event: &Option<indel::Event>) -> Self {
        event.clone().map_or(Shown::Reference, Shown::Event)
    }

    /// Classify an alignment from its CIGAR event alone, ignoring quality tags.
    pub(crate) fn from_alignment(
        record: &Record,
        reference: &[u8],
        pos: usize,
        qpos: usize,
        signed: i32,
        max_indel_len: usize,
    ) -> Self {
        if signed == 0 {
            Shown::Reference
        } else if signed.unsigned_abs() as usize > max_indel_len {
            Shown::Other {
                deletion: signed < 0,
                len: signed.unsigned_abs() as usize,
            }
        } else {
            indel::event_at(record, reference, pos, qpos, signed)
                .map_or(Shown::Unknown, Shown::Event)
        }
    }
}

/// Why an alignment's indel evidence could not be scored.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum Reason {
    /// Mates disagree about the allele.
    #[default]
    Discordant,
    NoIndelQuality,
    NoAlignmentQuality,
    TooLong,
}

impl Reason {
    pub(crate) fn label(self) -> &'static str {
        match self {
            Reason::Discordant => "discordant_mates",
            Reason::NoIndelQuality => "missing_bi_bd",
            Reason::NoAlignmentQuality => "missing_ai_ad",
            Reason::TooLong => "exceeds_max_indel_len",
        }
    }
}

/// A molecule left out of DP/AD/AF because its indel evidence is missing,
/// unscorable, or discordant between mates. Retained so each candidate can ask
/// whether this molecule could have supported or contradicted it.
#[derive(Default)]
pub(crate) struct Unscored {
    pub(crate) shown: Vec<Shown>,
    /// Longest right-flank alignment among the molecule's alignments.
    pub(crate) right_ref_span: usize,
    pub(crate) reverse: bool,
    /// Why the first alignment was unscored.
    pub(crate) reason: Reason,
}

impl Unscored {
    pub(crate) fn add(
        &mut self,
        shown: Shown,
        right_ref_span: usize,
        reverse: bool,
        reason: Reason,
    ) {
        if self.shown.is_empty() {
            self.reason = reason;
        }
        if !self.shown.contains(&shown) {
            self.shown.push(shown);
        }
        self.right_ref_span = self.right_ref_span.max(right_ref_span);
        self.reverse |= reverse;
    }

    pub(crate) fn may_support(&self, event: &indel::Event) -> bool {
        self.shown.iter().any(|s| match s {
            Shown::Event(e) => e == event,
            Shown::Unknown => true,
            _ => false,
        })
    }

    /// Counts toward the candidate's eligible depth as a non-supporting molecule.
    pub(crate) fn may_contradict(&self, event: &indel::Event, required_span: usize) -> bool {
        self.right_ref_span >= required_span
            && self.shown.iter().any(|s| match s {
                Shown::Event(e) => e != event,
                _ => true,
            })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unscored_molecules_support_or_contradict_only_what_they_could_show() {
        let deletion = |start, len: usize| indel::Event {
            start,
            deleted: vec![b'A'; len],
            inserted: vec![],
        };
        let target = deletion(10, 6);
        let mut unscored = Unscored::default();
        unscored.add(Shown::Event(target.clone()), 40, false, Reason::Discordant);
        assert!(unscored.may_support(&target));
        assert!(!unscored.may_contradict(&target, 6));

        // A different allele or an overlength event cannot support the target
        // but contradicts it when it aligns through the right flank.
        for other in [
            Shown::Event(deletion(10, 7)),
            Shown::Other {
                deletion: true,
                len: 60,
            },
            Shown::Reference,
        ] {
            let mut unscored = Unscored::default();
            unscored.add(other, 6, false, Reason::Discordant);
            assert!(!unscored.may_support(&target));
            assert!(unscored.may_contradict(&target, 6));
            assert!(!unscored.may_contradict(&target, 7));
        }

        // Discordant mates (event vs reference) could go either way; an
        // unclassifiable event could be anything.
        let mut discordant = Unscored::default();
        discordant.add(Shown::Event(target.clone()), 0, false, Reason::Discordant);
        discordant.add(Shown::Reference, 20, true, Reason::Discordant);
        assert!(discordant.may_support(&target) && discordant.may_contradict(&target, 6));
        let mut unknown = Unscored::default();
        unknown.add(Shown::Unknown, 20, false, Reason::Discordant);
        assert!(unknown.may_support(&target) && unknown.may_contradict(&target, 6));
    }
}
