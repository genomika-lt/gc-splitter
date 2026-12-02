//! Slicing of base-modification tags (MM/ML, SAMtags §1.7) to a sub-range
//! of the read. Input is unaligned, so positions follow SEQ as stored.

use crate::bam::{NT16, Record};

struct Group {
    /// e.g. `C+m?` (everything before the first comma)
    header: Vec<u8>,
    /// probabilities per call in ML
    ncodes: usize,
    /// read positions of the bases this group counts
    eligible: Vec<u32>,
    /// index into `eligible` of every call
    calls: Vec<u32>,
    /// offset of this group's first probability in ML
    ml_off: usize,
}

pub struct Mods {
    groups: Vec<Group>,
    ml: Option<Vec<u8>>,
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'U' => b'A',
        other => other,
    }
}

impl Mods {
    /// Parse MM (and optionally ML, `B:C`). `None` if the tags are malformed
    /// or inconsistent with the read; the caller then drops them.
    pub fn parse(mm: &[u8], ml: Option<&[u8]>, rec: &Record) -> Option<Mods> {
        let seq: Vec<u8> = (0..rec.l_seq).map(|i| NT16[rec.base(i) as usize]).collect();
        let mut groups = Vec::new();
        let mut ml_off = 0;
        for part in mm.split(|&b| b == b';').filter(|p| !p.is_empty()) {
            let mut items = part.split(|&b| b == b',');
            let header = items.next()?;
            if header.len() < 3 || !matches!(header[1], b'+' | b'-') {
                return None;
            }
            let mut codes = &header[2..];
            if let Some((last, rest)) = codes.split_last()
                && matches!(last, b'.' | b'?')
            {
                codes = rest;
            }
            if codes.is_empty() {
                return None;
            }
            let ncodes = if codes.iter().all(u8::is_ascii_digit) {
                1
            } else {
                codes.len()
            };
            let base = header[0].to_ascii_uppercase();
            let target = if header[1] == b'-' {
                complement(base)
            } else {
                base
            };
            let eligible: Vec<u32> = (0..seq.len() as u32)
                .filter(|&i| target == b'N' || seq[i as usize] == target)
                .collect();
            let mut calls = Vec::new();
            let mut idx: u64 = 0;
            for skip in items {
                let skip: u64 = std::str::from_utf8(skip).ok()?.trim().parse().ok()?;
                idx += skip;
                if idx >= eligible.len() as u64 {
                    return None;
                }
                calls.push(idx as u32);
                idx += 1;
            }
            let n = calls.len() * ncodes;
            groups.push(Group {
                header: header.to_vec(),
                ncodes,
                eligible,
                calls,
                ml_off,
            });
            ml_off += n;
        }
        if let Some(ml) = ml
            && ml.len() != ml_off
        {
            return None;
        }
        Some(Mods {
            groups,
            ml: ml.map(<[u8]>::to_vec),
        })
    }

    pub fn has_ml(&self) -> bool {
        self.ml.is_some()
    }

    /// MM string (without NUL) and ML bytes for bases `start..end`.
    pub fn slice(&self, start: usize, end: usize, mm: &mut Vec<u8>, ml: &mut Vec<u8>) {
        for g in &self.groups {
            let first = g.eligible.partition_point(|&p| (p as usize) < start) as u32;
            let last = g.eligible.partition_point(|&p| (p as usize) < end) as u32;
            let lo = g.calls.partition_point(|&c| c < first);
            let hi = g.calls.partition_point(|&c| c < last);
            mm.extend_from_slice(&g.header);
            let mut next = first;
            for &c in &g.calls[lo..hi] {
                mm.push(b',');
                mm.extend_from_slice((c - next).to_string().as_bytes());
                next = c + 1;
            }
            mm.push(b';');
            if let Some(all) = &self.ml {
                let a = g.ml_off + lo * g.ncodes;
                let b = g.ml_off + hi * g.ncodes;
                ml.extend_from_slice(&all[a..b]);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn record(seq: &[u8]) -> Vec<u8> {
        let code = |c: u8| NT16.iter().position(|&x| x == c).unwrap() as u8;
        let mut d = vec![0u8; 32];
        d[8] = 2;
        d[16..20].copy_from_slice(&(seq.len() as u32).to_le_bytes());
        d.extend_from_slice(b"r\0");
        for pair in seq.chunks(2) {
            d.push(code(pair[0]) << 4 | pair.get(1).map_or(0, |&c| code(c)));
        }
        d.extend(std::iter::repeat_n(30u8, seq.len()));
        d
    }

    #[test]
    fn slice_mm_ml() {
        // C positions: 1, 3, 6, 8
        let data = record(b"ACGCAACTCA");
        let rec = Record::parse(&data).unwrap();
        // calls on C #0, #2, #3 ; two codes (m,h) per call
        let mods = Mods::parse(b"C+mh?,0,1,0;", Some(&[1, 2, 3, 4, 5, 6]), &rec).unwrap();
        let (mut mm, mut ml) = (Vec::new(), Vec::new());
        mods.slice(2, 10, &mut mm, &mut ml); // C at 3,6,8 -> calls at 6 and 8
        assert_eq!(mm, b"C+mh?,1,0;");
        assert_eq!(ml, [3, 4, 5, 6]);
        let (mut mm, mut ml) = (Vec::new(), Vec::new());
        mods.slice(0, 4, &mut mm, &mut ml); // C at 1,3 -> call at 1
        assert_eq!(mm, b"C+mh?,0;");
        assert_eq!(ml, [1, 2]);
        let (mut mm, mut ml) = (Vec::new(), Vec::new());
        mods.slice(4, 6, &mut mm, &mut ml);
        assert_eq!(mm, b"C+mh?;");
        assert!(ml.is_empty());
    }

    #[test]
    fn minus_strand_and_invalid() {
        let data = record(b"ACGCAACTCA");
        let rec = Record::parse(&data).unwrap();
        // G-m counts C in SEQ
        let mods = Mods::parse(b"G-m,3;", None, &rec).unwrap();
        let (mut mm, mut ml) = (Vec::new(), Vec::new());
        mods.slice(5, 10, &mut mm, &mut ml);
        assert_eq!(mm, b"G-m,1;");
        assert!(Mods::parse(b"C+m,4;", None, &rec).is_none()); // only 4 Cs
        assert!(Mods::parse(b"C+m,0;", Some(&[1, 2]), &rec).is_none()); // ML count
    }
}
