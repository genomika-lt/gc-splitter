//! SAM text output.

use std::io;

use crate::aux::{self, elem_size};
use crate::bam::{Header, NT16, Record};

/// Format like C's `%g` (what htslib uses for float tags).
pub fn fmt_g(v: f64) -> String {
    if v == 0.0 {
        return if v.is_sign_negative() {
            "-0".into()
        } else {
            "0".into()
        };
    }
    if v.is_nan() {
        return "nan".into();
    }
    if v.is_infinite() {
        return if v > 0.0 { "inf".into() } else { "-inf".into() };
    }
    let sci = format!("{v:.5e}");
    let (mant, exp) = sci.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let trim = |s: &str| -> String {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s.to_string()
        }
    };
    if !(-4..6).contains(&exp) {
        let sign = if exp < 0 { '-' } else { '+' };
        format!("{}e{sign}{:02}", trim(mant), exp.abs())
    } else {
        trim(&format!("{:.*}", (5 - exp) as usize, v))
    }
}

pub fn header_text(h: &Header) -> Vec<u8> {
    let mut t = h.text.clone();
    if !t.is_empty() && t.last() != Some(&b'\n') {
        t.push(b'\n');
    }
    t
}

fn push_num(out: &mut Vec<u8>, v: impl std::fmt::Display) {
    out.extend_from_slice(v.to_string().as_bytes());
}

fn ref_name(h: &Header, id: i32) -> &[u8] {
    usize::try_from(id)
        .ok()
        .and_then(|i| h.refs.get(i))
        .map_or(b"*", |r| &r.0)
}

/// Convert a buffer of BAM records to SAM lines.
pub fn records_to_sam(batch: &[u8], h: &Header) -> io::Result<Vec<u8>> {
    let mut out = Vec::with_capacity(batch.len() * 2);
    let mut pos = 0;
    while pos < batch.len() {
        let size = u32::from_le_bytes(batch[pos..pos + 4].try_into().unwrap()) as usize;
        let rec = Record::parse(&batch[pos + 4..pos + 4 + size])?;
        pos += 4 + size;

        out.extend_from_slice(rec.name());
        out.push(b'\t');
        push_num(&mut out, rec.flag());
        out.push(b'\t');
        out.extend_from_slice(ref_name(h, rec.ref_id()));
        out.push(b'\t');
        push_num(&mut out, rec.pos() + 1);
        out.push(b'\t');
        push_num(&mut out, rec.mapq());
        out.extend_from_slice(b"\t*\t");
        let (rid, nid) = (rec.ref_id(), rec.next_ref_id());
        if nid >= 0 && nid == rid {
            out.push(b'=');
        } else {
            out.extend_from_slice(ref_name(h, nid));
        }
        out.push(b'\t');
        push_num(&mut out, rec.next_pos() + 1);
        out.push(b'\t');
        push_num(&mut out, rec.tlen());
        out.push(b'\t');
        if rec.l_seq == 0 {
            out.push(b'*');
        } else {
            out.extend((0..rec.l_seq).map(|i| NT16[rec.base(i) as usize]));
        }
        out.push(b'\t');
        if rec.has_qual() {
            out.extend(rec.qual().iter().map(|q| q + 33));
        } else {
            out.push(b'*');
        }
        for f in aux::parse(rec.aux())? {
            out.push(b'\t');
            out.extend_from_slice(&f.tag);
            out.push(b':');
            match f.ty {
                b'A' => {
                    out.extend_from_slice(b"A:");
                    out.push(f.val[0]);
                }
                b'f' => {
                    out.extend_from_slice(b"f:");
                    out.extend_from_slice(fmt_g(f.as_f64().unwrap()).as_bytes());
                }
                b'Z' | b'H' => {
                    out.push(f.ty);
                    out.push(b':');
                    out.extend_from_slice(&f.val[..f.val.len() - 1]);
                }
                b'B' => {
                    let (sub, n, bytes) = f.as_array().unwrap();
                    out.extend_from_slice(b"B:");
                    out.push(sub);
                    let size = elem_size(sub).unwrap();
                    for i in 0..n {
                        out.push(b',');
                        if sub == b'f' {
                            let v = f32::from_le_bytes(
                                bytes[i * size..i * size + 4].try_into().unwrap(),
                            );
                            out.extend_from_slice(fmt_g(v as f64).as_bytes());
                        } else {
                            push_num(&mut out, aux::array_int(sub, bytes, i));
                        }
                    }
                }
                _ => {
                    out.extend_from_slice(b"i:");
                    push_num(&mut out, f.as_i64().unwrap());
                }
            }
        }
        out.push(b'\n');
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::fmt_g;

    #[test]
    fn g_format() {
        let cases = [
            (14.2132_f32 as f64, "14.2132"),
            (1.0938_f32 as f64, "1.0938"),
            (93.6924_f32 as f64, "93.6924"),
            (100.0, "100"),
            (0.5, "0.5"),
            (1234567.0, "1.23457e+06"),
            (0.0001, "0.0001"),
            (0.00001234, "1.234e-05"),
            (-2.5, "-2.5"),
            (999999.5, "1e+06"),
        ];
        for (v, s) in cases {
            assert_eq!(fmt_g(v), s, "{v}");
        }
    }
}
