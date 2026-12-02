//! Parsing and writing of BAM auxiliary (tag) fields.

use std::io;

use crate::bam::invalid;

#[derive(Clone, Copy)]
pub struct Field<'a> {
    pub tag: [u8; 2],
    pub ty: u8,
    /// The complete encoded field (tag, type and value).
    pub raw: &'a [u8],
    /// The encoded value only.
    pub val: &'a [u8],
}

pub fn elem_size(ty: u8) -> Option<usize> {
    match ty {
        b'A' | b'c' | b'C' => Some(1),
        b's' | b'S' => Some(2),
        b'i' | b'I' | b'f' => Some(4),
        _ => None,
    }
}

/// Split encoded aux data into fields.
pub fn parse(aux: &[u8]) -> io::Result<Vec<Field<'_>>> {
    let mut fields = Vec::new();
    let mut p = 0;
    while p < aux.len() {
        if p + 3 > aux.len() {
            return Err(invalid("truncated aux field"));
        }
        let ty = aux[p + 2];
        let v = p + 3;
        let len = match ty {
            b'Z' | b'H' => aux[v..]
                .iter()
                .position(|&b| b == 0)
                .map(|n| n + 1)
                .ok_or_else(|| invalid("unterminated aux string"))?,
            b'B' => {
                if v + 5 > aux.len() {
                    return Err(invalid("truncated aux array"));
                }
                let size = elem_size(aux[v]).ok_or_else(|| invalid("bad aux array type"))?;
                let n = u32::from_le_bytes(aux[v + 1..v + 5].try_into().unwrap()) as usize;
                5 + n * size
            }
            t => {
                elem_size(t).ok_or_else(|| invalid(format!("unknown aux type '{}'", t as char)))?
            }
        };
        if v + len > aux.len() {
            return Err(invalid("truncated aux field"));
        }
        fields.push(Field {
            tag: [aux[p], aux[p + 1]],
            ty,
            raw: &aux[p..v + len],
            val: &aux[v..v + len],
        });
        p = v + len;
    }
    Ok(fields)
}

impl<'a> Field<'a> {
    pub fn as_i64(&self) -> Option<i64> {
        let v = self.val;
        Some(match self.ty {
            b'c' => v[0] as i8 as i64,
            b'C' => v[0] as i64,
            b's' => i16::from_le_bytes([v[0], v[1]]) as i64,
            b'S' => u16::from_le_bytes([v[0], v[1]]) as i64,
            b'i' => i32::from_le_bytes(v[..4].try_into().unwrap()) as i64,
            b'I' => u32::from_le_bytes(v[..4].try_into().unwrap()) as i64,
            _ => return None,
        })
    }

    pub fn as_f64(&self) -> Option<f64> {
        match self.ty {
            b'f' => Some(f32::from_le_bytes(self.val[..4].try_into().unwrap()) as f64),
            _ => self.as_i64().map(|v| v as f64),
        }
    }

    /// String value of a `Z` field, without the NUL.
    pub fn as_str(&self) -> Option<&'a [u8]> {
        (self.ty == b'Z').then(|| &self.val[..self.val.len() - 1])
    }

    /// (element type, element count, element bytes) of a `B` field.
    pub fn as_array(&self) -> Option<(u8, usize, &'a [u8])> {
        if self.ty != b'B' {
            return None;
        }
        let n = u32::from_le_bytes(self.val[1..5].try_into().unwrap()) as usize;
        Some((self.val[0], n, &self.val[5..]))
    }
}

/// Read element `i` of an integer array.
pub fn array_int(sub: u8, bytes: &[u8], i: usize) -> i64 {
    match sub {
        b'c' => bytes[i] as i8 as i64,
        b'C' => bytes[i] as i64,
        b's' => i16::from_le_bytes([bytes[2 * i], bytes[2 * i + 1]]) as i64,
        b'S' => u16::from_le_bytes([bytes[2 * i], bytes[2 * i + 1]]) as i64,
        b'i' => i32::from_le_bytes(bytes[4 * i..4 * i + 4].try_into().unwrap()) as i64,
        b'I' => u32::from_le_bytes(bytes[4 * i..4 * i + 4].try_into().unwrap()) as i64,
        _ => 0,
    }
}

pub fn put_int(out: &mut Vec<u8>, tag: [u8; 2], v: i64) {
    out.extend_from_slice(&tag);
    if let Ok(v) = i32::try_from(v) {
        out.push(b'i');
        out.extend_from_slice(&v.to_le_bytes());
    } else {
        out.push(b'I');
        out.extend_from_slice(&(v.clamp(0, u32::MAX as i64) as u32).to_le_bytes());
    }
}

pub fn put_f32(out: &mut Vec<u8>, tag: [u8; 2], v: f32) {
    out.extend_from_slice(&tag);
    out.push(b'f');
    out.extend_from_slice(&v.to_le_bytes());
}

pub fn put_str(out: &mut Vec<u8>, tag: [u8; 2], s: &[u8]) {
    out.extend_from_slice(&tag);
    out.push(b'Z');
    out.extend_from_slice(s);
    out.push(0);
}

/// Write a `B` array from already-encoded element bytes.
pub fn put_array(out: &mut Vec<u8>, tag: [u8; 2], sub: u8, count: usize, bytes: &[u8]) {
    out.extend_from_slice(&tag);
    out.push(b'B');
    out.push(sub);
    out.extend_from_slice(&(count as u32).to_le_bytes());
    out.extend_from_slice(bytes);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_and_write() {
        let mut aux = Vec::new();
        put_int(&mut aux, *b"ns", 5469);
        put_f32(&mut aux, *b"qs", 14.25);
        put_str(&mut aux, *b"pi", b"abc");
        put_array(&mut aux, *b"mv", b'c', 3, &[6, 1, 0]);
        let f = parse(&aux).unwrap();
        assert_eq!(f.len(), 4);
        assert_eq!(f[0].as_i64(), Some(5469));
        assert_eq!(f[1].as_f64(), Some(14.25));
        assert_eq!(f[2].as_str(), Some(&b"abc"[..]));
        let (sub, n, bytes) = f[3].as_array().unwrap();
        assert_eq!((sub, n, array_int(sub, bytes, 0)), (b'c', 3, 6));
        assert_eq!(f.iter().map(|x| x.raw.len()).sum::<usize>(), aux.len());
    }

    #[test]
    fn rejects_truncated() {
        assert!(parse(b"nsi\x01\x02").is_err());
        assert!(parse(b"stZabc").is_err());
    }
}
