//! Allocation-free read and molecule identity for the pileup loop.
//!
//! A read is seen once per reference position it covers, so identifying it by
//! owned keys (a copy of the name and a formatted CIGAR) costs several heap
//! allocations per observation. Reads and molecules are instead identified by
//! a 128-bit MurmurHash3 of the same fields, computed into a reused buffer.
//!
//! Collision risk: for `n` distinct identities in one chunk (a few hundred
//! thousand at most) the chance that any two share a 128-bit hash is about
//! `n^2 / 2^129`, below `1e-27`. MurmurHash3 is not adversarially secure, but
//! BAM names and CIGARs are not chosen to attack it, and a collision would
//! only merge two reads' cached alignment errors or two mates' identities.

use crate::snv_caller::Observation;
use rust_htslib::bam::record::{Aux, Record};
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

fn fmix64(mut k: u64) -> u64 {
    k ^= k >> 33;
    k = k.wrapping_mul(0xff51_afd7_ed55_8ccd);
    k ^= k >> 33;
    k = k.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    k ^ (k >> 33)
}

/// MurmurHash3 x64 128-bit with seed 0 (Austin Appleby, public domain).
/// The result is `h1 | h2 << 64`.
pub(crate) fn murmur3_x64_128(data: &[u8]) -> u128 {
    const C1: u64 = 0x87c3_7b91_1142_53d5;
    const C2: u64 = 0x4cf5_ad43_2745_937f;
    let (mut h1, mut h2) = (0u64, 0u64);
    let mut blocks = data.chunks_exact(16);
    for block in &mut blocks {
        let k1 = u64::from_le_bytes(block[..8].try_into().expect("8 bytes"));
        let k2 = u64::from_le_bytes(block[8..].try_into().expect("8 bytes"));
        h1 ^= k1.wrapping_mul(C1).rotate_left(31).wrapping_mul(C2);
        h1 = h1
            .rotate_left(27)
            .wrapping_add(h2)
            .wrapping_mul(5)
            .wrapping_add(0x52dc_e729);
        h2 ^= k2.wrapping_mul(C2).rotate_left(33).wrapping_mul(C1);
        h2 = h2
            .rotate_left(31)
            .wrapping_add(h1)
            .wrapping_mul(5)
            .wrapping_add(0x3849_5ab5);
    }
    let tail = blocks.remainder();
    let (mut k1, mut k2) = (0u64, 0u64);
    for (i, &byte) in tail.iter().enumerate() {
        if i < 8 {
            k1 |= (byte as u64) << (8 * i);
        } else {
            k2 |= (byte as u64) << (8 * (i - 8));
        }
    }
    if tail.len() > 8 {
        h2 ^= k2.wrapping_mul(C2).rotate_left(33).wrapping_mul(C1);
    }
    if !tail.is_empty() {
        h1 ^= k1.wrapping_mul(C1).rotate_left(31).wrapping_mul(C2);
    }
    h1 ^= data.len() as u64;
    h2 ^= data.len() as u64;
    h1 = h1.wrapping_add(h2);
    h2 = h2.wrapping_add(h1);
    h1 = fmix64(h1);
    h2 = fmix64(h2);
    h1 = h1.wrapping_add(h2);
    h2 = h2.wrapping_add(h1);
    (h1 as u128) | ((h2 as u128) << 64)
}

/// Whether a read name represents an unavailable SAM QNAME (`*` or empty).
#[inline]
pub(crate) fn is_anonymous(name: &[u8]) -> bool {
    name.is_empty() || name == b"*"
}

fn has_pair_coordinates(record: &Record) -> bool {
    record.is_paired()
        && !record.is_mate_unmapped()
        && record.mtid() >= 0
        && record.mpos() >= 0
        && (record.is_first_in_template() != record.is_last_in_template())
}

/// Coordinate-sorted input puts all records that could duplicate the same end together.
/// Without query names there is no way to match multiple R1s to multiple R2s reliably.
/// Check primary records before quality filtering, which can hide one end of each of two pairs.
#[derive(Default)]
pub(crate) struct AnonymousPairs {
    start: Option<(i32, i64)>,
    ends: std::collections::HashSet<(Option<String>, i32, i64, bool)>,
}

impl AnonymousPairs {
    pub(crate) fn observe(&mut self, rec: &Record) -> anyhow::Result<()> {
        if !is_anonymous(rec.qname())
            || !has_pair_coordinates(rec)
            || rec.is_unmapped()
            || rec.is_secondary()
            || rec.is_supplementary()
        {
            return Ok(());
        }
        let start = (rec.tid(), rec.pos());
        if self.start != Some(start) {
            self.start = Some(start);
            self.ends.clear();
        }
        let group = match rec.aux(b"RG") {
            Ok(Aux::String(rg)) => Some(rg.to_owned()),
            _ => None,
        };
        if !self
            .ends
            .insert((group, rec.mtid(), rec.mpos(), rec.is_first_in_template()))
        {
            anyhow::bail!("ambiguous anonymous paired reads at BAM target {} position {}: multiple templates share a read group and mate coordinates; supply a BAM with template names",
                rec.tid(), rec.pos() + 1);
        }
        Ok(())
    }
}

/// Region queries can see different subsets of coincident mates. Validate the whole input
/// once before assigning identities across those regions.
pub(crate) fn validate_anonymous_pairs(path: &std::path::Path) -> anyhow::Result<()> {
    use anyhow::Context;
    use rust_htslib::bam::{Read, Reader};
    let mut reader = Reader::from_path(path)?;
    let mut rec = Record::new();
    let mut pairs = AnonymousPairs::default();
    while let Some(result) = reader.read(&mut rec) {
        result?;
        pairs
            .observe(&rec)
            .with_context(|| format!("checking {}", path.display()))?;
    }
    Ok(())
}

/// Named mates share a template identity; anonymous mates use validated R1/R2 endpoints.
/// Other anonymous records use their BAM offset to distinguish coincident alignments.
pub(crate) fn molecule_key_at(
    scratch: &mut Vec<u8>,
    record: &Record,
    record_offset: Option<i64>,
) -> u128 {
    scratch.clear();
    let name = record.qname();
    scratch.extend_from_slice(&(name.len() as u16).to_le_bytes());
    scratch.extend_from_slice(name);
    match record.aux(b"RG") {
        Ok(Aux::String(group)) => {
            scratch.push(1);
            scratch.extend_from_slice(&(group.len() as u32).to_le_bytes());
            scratch.extend_from_slice(group.as_bytes());
        }
        _ => scratch.push(0),
    }
    if is_anonymous(name) {
        if has_pair_coordinates(record) {
            let own = (record.tid(), record.pos());
            let mate = (record.mtid(), record.mpos());
            let (r1, r2) = if record.is_first_in_template() {
                (own, mate)
            } else {
                (mate, own)
            };
            scratch.push(3);
            scratch.extend_from_slice(&r1.0.to_le_bytes());
            scratch.extend_from_slice(&r1.1.to_le_bytes());
            scratch.extend_from_slice(&r2.0.to_le_bytes());
            scratch.extend_from_slice(&r2.1.to_le_bytes());
        } else {
            scratch.push(2);
            scratch.extend_from_slice(&record.tid().to_le_bytes());
            scratch.extend_from_slice(&record.pos().to_le_bytes());
            match record_offset {
                Some(off) => {
                    scratch.push(1);
                    scratch.extend_from_slice(&off.to_le_bytes());
                }
                None => scratch.push(0),
            }
        }
    } else if record.is_paired() {
        scratch.push(0);
    } else {
        scratch.push(1);
        scratch.extend_from_slice(&record.tid().to_le_bytes());
        scratch.extend_from_slice(&record.pos().to_le_bytes());
    }
    murmur3_x64_128(scratch)
}

/// Hasher for keys that are already well-mixed 128-bit hashes.
#[derive(Default)]
pub(crate) struct KeyHasher(u64);

impl Hasher for KeyHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0 ^ b as u64).wrapping_mul(0x0100_0000_01b3);
        }
    }
    fn write_u128(&mut self, key: u128) {
        self.0 = key as u64 ^ (key >> 64) as u64;
    }
}

pub(crate) type KeyMap<V> = HashMap<u128, V, BuildHasherDefault<KeyHasher>>;

#[derive(Clone, Copy)]
struct Slot {
    stamp: u32,
    conflict: bool,
    /// The disagreeing mate's base when the mates lie on opposite strands, else 0.
    other: u8,
    observation: Observation,
}

/// One observation per molecule at the current site, indexed by a dense
/// molecule number. Moving to the next site is O(1): slots carry the stamp of
/// the site that wrote them. Observations come out in first-seen order, so the
/// result does not depend on hash order.
#[derive(Default)]
pub(crate) struct SiteMolecules {
    stamp: u32,
    slots: Vec<Slot>,
    order: Vec<u32>,
}

impl SiteMolecules {
    pub(crate) fn begin(&mut self) {
        self.stamp = self.stamp.wrapping_add(1);
        if self.stamp == 0 {
            for slot in &mut self.slots {
                slot.stamp = 0;
            }
            self.stamp = 1;
        }
        self.order.clear();
    }

    /// Record `observation` for `molecule`. Mates that show different bases
    /// are discordant and the molecule is dropped for this site (when they lie
    /// on opposite strands, both bases are kept for the mate-pair test); mates
    /// that agree keep the observation with the lower error probability, marked
    /// as seen on both strands when the mates lie on opposite strands.
    pub(crate) fn add(&mut self, molecule: u32, observation: Observation, discordant: &mut u64) {
        let index = molecule as usize;
        if index >= self.slots.len() {
            let empty = Slot {
                stamp: 0,
                conflict: false,
                other: 0,
                observation,
            };
            self.slots.resize(index + 1, empty);
        }
        let slot = &mut self.slots[index];
        if slot.stamp != self.stamp {
            *slot = Slot {
                stamp: self.stamp,
                conflict: false,
                other: 0,
                observation,
            };
            self.order.push(molecule);
        } else if slot.conflict {
        } else if slot.observation.base != observation.base {
            slot.conflict = true;
            if observation.second != slot.observation.second
                && observation.reverse != slot.observation.reverse
            {
                slot.other = observation.base;
            }
            *discordant += 1;
        } else {
            let both_strands = slot.observation.both_strands
                || (observation.second != slot.observation.second
                    && observation.reverse != slot.observation.reverse);
            let pair_end_distance = slot
                .observation
                .pair_end_distance
                .max(observation.pair_end_distance);
            if observation.error_probability() < slot.observation.error_probability() {
                slot.observation = observation;
            }
            slot.observation.both_strands = both_strands;
            slot.observation.pair_end_distance = pair_end_distance;
        }
    }

    /// The site's molecules, and in `disagreeing` the two bases of each
    /// molecule whose mates disagree on opposite strands.
    pub(crate) fn collect(&self, out: &mut Vec<Observation>, disagreeing: &mut Vec<[u8; 2]>) {
        out.clear();
        disagreeing.clear();
        for &m in &self.order {
            let slot = &self.slots[m as usize];
            if !slot.conflict {
                out.push(slot.observation);
            } else if slot.other != 0 {
                disagreeing.push([slot.observation.base, slot.other]);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::artifact::ReadEvidence;

    fn obs(base: u8, bq: u8) -> Observation {
        Observation {
            base,
            bq,
            mq: 60,
            alignment_error: 0.0,
            reverse: false,
            cycle: 0,
            second: false,
            both_strands: false,
            pair_end_distance: 0,
            evidence: ReadEvidence {
                frag: (0, 0),
                end_distance: 0,
                stratum: 0,
            },
        }
    }

    #[test]
    fn murmur3_matches_reference_vectors() {
        assert_eq!(murmur3_x64_128(b""), 0);
        // Published MurmurHash3_x64_128 outputs, seed 0, as h2:h1.
        let hello = murmur3_x64_128(b"hello");
        assert_eq!(hello as u64, 0xcbd8_a7b3_41bd_9b02);
        assert_eq!((hello >> 64) as u64, 0x5b1e_906a_48ae_1d19);
        let fox = murmur3_x64_128(b"The quick brown fox jumps over the lazy dog");
        assert_eq!(fox as u64, 0xe34b_bc7b_bc07_1b6c);
        assert_eq!((fox >> 64) as u64, 0x7a43_3ca9_c49a_9347);
    }

    #[test]
    fn hash_depends_on_every_length_and_byte() {
        let mut seen = std::collections::HashSet::new();
        for n in 0..70usize {
            let mut data = vec![0u8; n];
            assert!(seen.insert(murmur3_x64_128(&data)));
            for i in 0..n {
                data[i] = 1;
                assert!(seen.insert(murmur3_x64_128(&data)));
                data[i] = 0;
            }
        }
    }

    #[test]
    fn mates_agreeing_keep_the_lower_error_and_disagreeing_mates_drop() {
        let mut site = SiteMolecules::default();
        let (mut discordant, mut out) = (0u64, Vec::new());
        site.begin();
        site.add(2, obs(b'A', 20), &mut discordant);
        site.add(2, obs(b'A', 30), &mut discordant);
        site.add(0, obs(b'C', 20), &mut discordant);
        site.add(0, obs(b'G', 20), &mut discordant);
        site.add(0, obs(b'C', 20), &mut discordant);
        site.collect(&mut out, &mut Vec::new());
        assert_eq!(discordant, 1);
        assert_eq!(out.len(), 1);
        assert_eq!((out[0].base, out[0].bq), (b'A', 30));
        // A new site starts clean.
        site.begin();
        site.add(0, obs(b'T', 11), &mut discordant);
        site.collect(&mut out, &mut Vec::new());
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].base, b'T');
    }

    #[test]
    fn molecule_key_distinguishes_contigs_and_anonymous_offsets() {
        use rust_htslib::bam::record::{Cigar, CigarString};
        let mut scratch = Vec::new();
        let make = |qname: &[u8], tid: i32, pos: i64, paired: bool| {
            let mut r = Record::new();
            let cig = CigarString(vec![Cigar::Match(10)]);
            r.set(qname, Some(&cig), &[b'A'; 10], &[30u8; 10]);
            r.set_tid(tid);
            r.set_pos(pos);
            if paired {
                r.set_paired();
            }
            r
        };
        let u0 = make(b"r1", 0, 100, false);
        let u1 = make(b"r1", 1, 100, false);
        assert_ne!(
            molecule_key_at(&mut scratch, &u0, Some(10)),
            molecule_key_at(&mut scratch, &u1, Some(10))
        );

        let a1 = make(b"*", 0, 100, false);
        let a2 = make(b"*", 0, 100, true);
        assert_ne!(
            molecule_key_at(&mut scratch, &a1, Some(100)),
            molecule_key_at(&mut scratch, &a1, Some(200))
        );
        assert_ne!(
            molecule_key_at(&mut scratch, &a2, Some(100)),
            molecule_key_at(&mut scratch, &a2, Some(200))
        );

        // Anonymous proper pairs with reciprocal mapped mate coordinates share a molecule key
        // regardless of their individual BAM offsets, while distinct pairs stay distinct.
        let make_pair_mate = |tid: i32, pos: i64, mtid: i32, mpos: i64, first: bool| {
            let mut r = Record::new();
            let cig = CigarString(vec![Cigar::Match(10)]);
            r.set(b"*", Some(&cig), &[b'A'; 10], &[30u8; 10]);
            r.set_tid(tid);
            r.set_pos(pos);
            r.set_mtid(mtid);
            r.set_mpos(mpos);
            r.set_paired();
            r.unset_unmapped();
            r.unset_mate_unmapped();
            if first {
                r.set_first_in_template();
            } else {
                r.set_last_in_template();
            }
            r
        };
        let p1_r1 = make_pair_mate(0, 100, 0, 200, true);
        let p1_r2 = make_pair_mate(0, 200, 0, 100, false);
        let p2_r1 = make_pair_mate(0, 101, 0, 201, true);
        let swapped = make_pair_mate(0, 100, 0, 200, false);
        assert_ne!(
            molecule_key_at(&mut scratch, &p1_r1, None),
            molecule_key_at(&mut scratch, &swapped, None)
        );
        let mut pairs = AnonymousPairs::default();
        pairs.observe(&p1_r1).unwrap();
        pairs.observe(&swapped).unwrap();
        let mut low_quality = p1_r1.clone();
        low_quality.set_mapq(0);
        assert!(pairs.observe(&low_quality).is_err());
        pairs.observe(&p2_r1).unwrap();
        assert_eq!(
            molecule_key_at(&mut scratch, &p1_r1, Some(100)),
            molecule_key_at(&mut scratch, &p1_r2, Some(200)),
        );
        assert_ne!(
            molecule_key_at(&mut scratch, &p1_r1, Some(100)),
            molecule_key_at(&mut scratch, &p2_r1, Some(300)),
        );
    }
}
