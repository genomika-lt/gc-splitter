//! Minimal BAM header and record handling (SAMv1 §4.2).

use std::io::{self, Read};

pub fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Decoded 4-bit base codes.
pub const NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

const FLAG_UNMAPPED: u16 = 0x4;
const FLAG_SECONDARY: u16 = 0x100;
const FLAG_SUPPLEMENTARY: u16 = 0x800;

#[derive(Clone, Debug)]
pub struct Header {
    /// SAM header text, without trailing NUL padding.
    pub text: Vec<u8>,
    /// Reference sequences (name, length); normally empty for uBAM.
    pub refs: Vec<(Vec<u8>, u32)>,
}

fn read_u32(r: &mut impl Read) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

impl Header {
    pub fn read(r: &mut impl Read) -> io::Result<Header> {
        let mut magic = [0u8; 4];
        r.read_exact(&mut magic).map_err(|e| match e.kind() {
            io::ErrorKind::UnexpectedEof => invalid("input is empty or not a BAM file"),
            _ => e,
        })?;
        if &magic != b"BAM\x01" {
            return Err(invalid("input is not a BAM file (bad magic)"));
        }
        let l_text = read_u32(r)? as usize;
        let mut text = vec![0u8; l_text];
        r.read_exact(&mut text)?;
        while text.last() == Some(&0) {
            text.pop();
        }
        let n_ref = read_u32(r)? as usize;
        let mut refs = Vec::with_capacity(n_ref.min(1 << 16));
        for _ in 0..n_ref {
            let l_name = read_u32(r)? as usize;
            let mut name = vec![0u8; l_name];
            r.read_exact(&mut name)?;
            while name.last() == Some(&0) {
                name.pop();
            }
            refs.push((name, read_u32(r)?));
        }
        Ok(Header { text, refs })
    }

    /// Serialise as the binary BAM header.
    pub fn to_bam(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(self.text.len() + 16);
        out.extend_from_slice(b"BAM\x01");
        out.extend_from_slice(&(self.text.len() as u32).to_le_bytes());
        out.extend_from_slice(&self.text);
        out.extend_from_slice(&(self.refs.len() as u32).to_le_bytes());
        for (name, len) in &self.refs {
            out.extend_from_slice(&(name.len() as u32 + 1).to_le_bytes());
            out.extend_from_slice(name);
            out.push(0);
            out.extend_from_slice(&len.to_le_bytes());
        }
        out
    }

    /// Append an `@PG` line chained (PP) to the last program in the header.
    pub fn add_pg(&mut self, name: &str, version: &str, cmdline: &str) {
        let text = String::from_utf8_lossy(&self.text).into_owned();
        let mut ids = Vec::new();
        let mut parents = Vec::new();
        for line in text.lines().filter(|l| l.starts_with("@PG\t")) {
            for field in line.split('\t').skip(1) {
                if let Some(v) = field.strip_prefix("ID:") {
                    ids.push(v.to_string());
                } else if let Some(v) = field.strip_prefix("PP:") {
                    parents.push(v.to_string());
                }
            }
        }
        // The chain leaf is the last program no other program names as parent.
        let leaf = ids.iter().rev().find(|id| !parents.contains(id)).cloned();
        let mut id = name.to_string();
        let mut k = 1;
        while ids.contains(&id) {
            id = format!("{name}.{k}");
            k += 1;
        }
        let cl: String = cmdline
            .chars()
            .map(|c| {
                if c == '\t' || c == '\n' || c == '\r' {
                    ' '
                } else {
                    c
                }
            })
            .collect();
        let mut line = format!("@PG\tID:{id}\tPN:{name}");
        if let Some(pp) = leaf {
            line.push_str(&format!("\tPP:{pp}"));
        }
        line.push_str(&format!("\tVN:{version}\tCL:{cl}\n"));
        if !self.text.is_empty() && self.text.last() != Some(&b'\n') {
            self.text.push(b'\n');
        }
        self.text.extend_from_slice(line.as_bytes());
    }
}

/// A borrowed view of one BAM record (excluding the `block_size` prefix).
pub struct Record<'a> {
    pub data: &'a [u8],
    pub l_seq: usize,
    name_end: usize,
    seq_off: usize,
    qual_off: usize,
    aux_off: usize,
}

impl<'a> Record<'a> {
    pub fn parse(data: &'a [u8]) -> io::Result<Record<'a>> {
        if data.len() < 32 {
            return Err(invalid("truncated BAM record"));
        }
        let l_read_name = data[8] as usize;
        let n_cigar = u16::from_le_bytes([data[12], data[13]]) as usize;
        let l_seq = u32::from_le_bytes(data[16..20].try_into().unwrap()) as usize;
        let name_end = 32 + l_read_name;
        let seq_off = name_end + 4 * n_cigar;
        let qual_off = seq_off + l_seq.div_ceil(2);
        let aux_off = qual_off + l_seq;
        if l_read_name == 0 || aux_off > data.len() {
            return Err(invalid("malformed BAM record"));
        }
        Ok(Record {
            data,
            l_seq,
            name_end,
            seq_off,
            qual_off,
            aux_off,
        })
    }

    pub fn ref_id(&self) -> i32 {
        i32::from_le_bytes(self.data[0..4].try_into().unwrap())
    }
    pub fn pos(&self) -> i32 {
        i32::from_le_bytes(self.data[4..8].try_into().unwrap())
    }
    pub fn mapq(&self) -> u8 {
        self.data[9]
    }
    pub fn n_cigar(&self) -> usize {
        u16::from_le_bytes([self.data[12], self.data[13]]) as usize
    }
    pub fn flag(&self) -> u16 {
        u16::from_le_bytes([self.data[14], self.data[15]])
    }
    pub fn next_ref_id(&self) -> i32 {
        i32::from_le_bytes(self.data[20..24].try_into().unwrap())
    }
    pub fn next_pos(&self) -> i32 {
        i32::from_le_bytes(self.data[24..28].try_into().unwrap())
    }
    pub fn tlen(&self) -> i32 {
        i32::from_le_bytes(self.data[28..32].try_into().unwrap())
    }
    /// Read name without the trailing NUL.
    pub fn name(&self) -> &'a [u8] {
        let n = &self.data[32..self.name_end];
        n.strip_suffix(&[0]).unwrap_or(n)
    }
    /// 4-bit packed sequence.
    pub fn seq_packed(&self) -> &'a [u8] {
        &self.data[self.seq_off..self.qual_off]
    }
    /// Base code (0..16) at position `i`.
    #[inline]
    pub fn base(&self, i: usize) -> u8 {
        let b = self.data[self.seq_off + i / 2];
        if i.is_multiple_of(2) { b >> 4 } else { b & 0xf }
    }
    /// Raw Phred qualities; all 0xFF when absent.
    pub fn qual(&self) -> &'a [u8] {
        &self.data[self.qual_off..self.aux_off]
    }
    pub fn has_qual(&self) -> bool {
        self.l_seq > 0 && self.data[self.qual_off] != 0xff
    }
    pub fn aux(&self) -> &'a [u8] {
        &self.data[self.aux_off..]
    }

    /// Reject anything that is not an unaligned primary record.
    pub fn check_unaligned(&self) -> io::Result<()> {
        let flag = self.flag();
        if flag & FLAG_UNMAPPED == 0
            || flag & (FLAG_SECONDARY | FLAG_SUPPLEMENTARY) != 0
            || self.n_cigar() != 0
        {
            return Err(invalid(format!(
                "read '{}' is aligned (flag {flag}); gc-splitter expects unaligned BAM (uBAM) input",
                String::from_utf8_lossy(self.name())
            )));
        }
        Ok(())
    }
}

/// Pack bases `start..end` of a 4-bit sequence into a new packed buffer.
pub fn slice_packed(packed: &[u8], start: usize, end: usize, out: &mut Vec<u8>) {
    let len = end - start;
    if start.is_multiple_of(2) {
        out.extend_from_slice(&packed[start / 2..start / 2 + len.div_ceil(2)]);
        if len % 2 == 1 {
            *out.last_mut().unwrap() &= 0xf0;
        }
    } else {
        let get = |i: usize| {
            let b = packed[i / 2];
            if i.is_multiple_of(2) { b >> 4 } else { b & 0xf }
        };
        let mut i = start;
        while i + 1 < end {
            out.push(get(i) << 4 | get(i + 1));
            i += 2;
        }
        if i < end {
            out.push(get(i) << 4);
        }
    }
}

/// Append a BAM record that copies the fixed fields of `parent` but has a
/// new name, sequence slice, qualities and aux data.
pub fn push_record(
    out: &mut Vec<u8>,
    parent: &Record,
    name: &[u8],
    start: usize,
    end: usize,
    aux: &[u8],
) -> io::Result<()> {
    if name.len() + 1 > 255 {
        return Err(invalid(format!(
            "read name too long for BAM: {}",
            String::from_utf8_lossy(name)
        )));
    }
    let len = end - start;
    let size_pos = out.len();
    out.extend_from_slice(&[0u8; 4]);
    let fixed = &parent.data[..32];
    out.extend_from_slice(&fixed[..8]);
    out.push((name.len() + 1) as u8);
    out.extend_from_slice(&fixed[9..12]); // mapq, bin
    out.extend_from_slice(&0u16.to_le_bytes()); // n_cigar_op
    out.extend_from_slice(&fixed[14..16]); // flag
    out.extend_from_slice(&(len as u32).to_le_bytes());
    out.extend_from_slice(&fixed[20..32]); // next refID, next pos, tlen
    out.extend_from_slice(name);
    out.push(0);
    slice_packed(parent.seq_packed(), start, end, out);
    out.extend_from_slice(&parent.qual()[start..end]);
    out.extend_from_slice(aux);
    let block_size = (out.len() - size_pos - 4) as u32;
    out[size_pos..size_pos + 4].copy_from_slice(&block_size.to_le_bytes());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn unpack(p: &[u8], n: usize) -> Vec<u8> {
        (0..n)
            .map(|i| {
                NT16[(if i % 2 == 0 {
                    p[i / 2] >> 4
                } else {
                    p[i / 2] & 0xf
                }) as usize]
            })
            .collect()
    }

    #[test]
    fn slicing_packed_sequences() {
        // ACGTN = 1,2,4,8,15
        let packed = [0x12, 0x48, 0xf0];
        for s in 0..5 {
            for e in s..=5 {
                let mut out = Vec::new();
                slice_packed(&packed, s, e, &mut out);
                assert_eq!(out.len(), (e - s).div_ceil(2));
                assert_eq!(unpack(&out, e - s), b"ACGTN"[s..e].to_vec());
                if (e - s) % 2 == 1 {
                    assert_eq!(out.last().unwrap() & 0xf, 0);
                }
            }
        }
    }

    #[test]
    fn pg_line_chains_to_leaf() {
        let mut h = Header {
            text: b"@HD\tVN:1.6\n@PG\tID:basecaller\tPN:dorado\n@PG\tID:trim\tPP:basecaller\n"
                .to_vec(),
            refs: vec![],
        };
        h.add_pg("gc-splitter", "0.1.0", "gc-splitter -i a\tb");
        let text = String::from_utf8(h.text).unwrap();
        assert!(text.ends_with(
            "@PG\tID:gc-splitter\tPN:gc-splitter\tPP:trim\tVN:0.1.0\tCL:gc-splitter -i a b\n"
        ));
    }

    #[test]
    fn pg_id_is_unique() {
        let mut h = Header {
            text: b"@PG\tID:gc-splitter\tPN:gc-splitter".to_vec(),
            refs: vec![],
        };
        h.add_pg("gc-splitter", "0.1.0", "x");
        let text = String::from_utf8(h.text).unwrap();
        assert!(text.contains("\n@PG\tID:gc-splitter.1\tPN:gc-splitter\tPP:gc-splitter\t"));
    }
}
