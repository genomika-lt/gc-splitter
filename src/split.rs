//! GC-window detection and construction of the split segments.

use std::io;
use std::sync::OnceLock;

use crate::aux::{self, Field};
use crate::bam::{self, Record, invalid};
use crate::modbase::Mods;

#[derive(Clone, Debug)]
pub struct Params {
    pub window: usize,
    /// Minimum number of G/C bases in a window for it to count as GC-rich;
    /// the smallest count with `count / window >= threshold`.
    pub min_gc: usize,
    pub min_length: usize,
}

impl Params {
    pub fn new(window: usize, threshold: f64, min_length: usize) -> Params {
        let min_gc = (0..=window)
            .find(|&c| c as f64 / window as f64 >= threshold)
            .unwrap_or(window + 1);
        Params {
            window,
            min_gc,
            min_length,
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Stats {
    pub reads_in: u64,
    pub bases_in: u64,
    pub reads_unchanged: u64,
    pub reads_split: u64,
    pub reads_discarded: u64,
    pub segments_out: u64,
    pub bases_out: u64,
    pub gc_regions_removed: u64,
    pub gc_bases_removed: u64,
    pub fragments_too_short: u64,
    pub bases_too_short: u64,
}

impl Stats {
    pub fn add(&mut self, o: &Stats) {
        self.reads_in += o.reads_in;
        self.bases_in += o.bases_in;
        self.reads_unchanged += o.reads_unchanged;
        self.reads_split += o.reads_split;
        self.reads_discarded += o.reads_discarded;
        self.segments_out += o.segments_out;
        self.bases_out += o.bases_out;
        self.gc_regions_removed += o.gc_regions_removed;
        self.gc_bases_removed += o.gc_bases_removed;
        self.fragments_too_short += o.fragments_too_short;
        self.bases_too_short += o.bases_too_short;
    }

    pub fn tsv(&self) -> String {
        let cols = [
            ("reads_in", self.reads_in),
            ("bases_in", self.bases_in),
            ("reads_unchanged", self.reads_unchanged),
            ("reads_split", self.reads_split),
            ("reads_discarded", self.reads_discarded),
            ("segments_out", self.segments_out),
            ("bases_out", self.bases_out),
            ("gc_regions_removed", self.gc_regions_removed),
            ("gc_bases_removed", self.gc_bases_removed),
            ("fragments_too_short", self.fragments_too_short),
            ("bases_too_short", self.bases_too_short),
        ];
        let head: Vec<_> = cols.iter().map(|c| c.0.to_string()).collect();
        let vals: Vec<_> = cols.iter().map(|c| c.1.to_string()).collect();
        format!("{}\n{}\n", head.join("\t"), vals.join("\t"))
    }
}

/// Per-thread reusable buffers.
#[derive(Default)]
pub struct Scratch {
    gc: Vec<u8>,
    removed: Vec<(usize, usize)>,
    aux: Vec<u8>,
    name: Vec<u8>,
    mm: Vec<u8>,
    ml: Vec<u8>,
}

/// Find GC-rich windows and merge overlapping or adjacent ones into the
/// regions to remove. `gc[i]` is 1 if base i is G or C.
pub fn gc_regions(gc: &[u8], p: &Params, out: &mut Vec<(usize, usize)>) {
    out.clear();
    let (n, w) = (gc.len(), p.window);
    if n < w || w == 0 {
        return;
    }
    let mut count: usize = gc[..w].iter().map(|&b| b as usize).sum();
    for i in 0..=n - w {
        if i > 0 {
            count = count + gc[i + w - 1] as usize - gc[i - 1] as usize;
        }
        if count >= p.min_gc {
            match out.last_mut() {
                Some(last) if i <= last.1 => last.1 = i + w,
                _ => out.push((i, i + w)),
            }
        }
    }
}

fn err_table() -> &'static [f64; 256] {
    static T: OnceLock<[f64; 256]> = OnceLock::new();
    T.get_or_init(|| std::array::from_fn(|q| 10f64.powf(-(q as f64) / 10.0)))
}

/// Dorado-style read quality: Phred of the mean per-base error probability.
pub fn mean_qscore(qual: &[u8]) -> f64 {
    if qual.is_empty() {
        return 0.0;
    }
    let t = err_table();
    let sum: f64 = qual.iter().map(|&q| t[q as usize]).sum();
    -10.0 * (sum / qual.len() as f64).log10()
}

/// Signal-space information of the parent read.
struct Signal {
    ns: i64,
    ts: i64,
    /// stride and, for each base, its index in the move table
    moves: Option<(i64, Vec<u32>)>,
}

/// What a parent read contributes to all its segments.
struct Parent<'a> {
    fields: Vec<Field<'a>>,
    signal: Option<Signal>,
    sp: i64,
    du: Option<f64>,
    pi: &'a [u8],
    mods: Option<Mods>,
}

impl<'a> Parent<'a> {
    fn new(rec: &Record<'a>) -> io::Result<Parent<'a>> {
        let fields = aux::parse(rec.aux()).map_err(|e| {
            invalid(format!(
                "{e} in read '{}'",
                String::from_utf8_lossy(rec.name())
            ))
        })?;
        let get = |t: &[u8; 2]| fields.iter().find(|f| &f.tag == t);
        let ns = get(b"ns").and_then(|f| f.as_i64());
        let ts = get(b"ts").and_then(|f| f.as_i64()).unwrap_or(0);
        let signal = ns.filter(|&ns| ns >= ts && ts >= 0).map(|ns| Signal {
            ns,
            ts,
            moves: get(b"mv").and_then(|f| move_index(f, rec.l_seq)),
        });
        let mm = fields.iter().find(|f| &f.tag == b"MM" || &f.tag == b"Mm");
        let ml = fields.iter().find(|f| &f.tag == b"ML" || &f.tag == b"Ml");
        let mn = get(b"MN").and_then(|f| f.as_i64());
        let mods = match (mm.and_then(|f| f.as_str()), mn) {
            (Some(_), Some(mn)) if mn != rec.l_seq as i64 => None,
            (Some(mm), _) => {
                let ml = ml
                    .and_then(|f| f.as_array())
                    .filter(|a| a.0 == b'C')
                    .map(|a| a.2);
                Mods::parse(mm, ml, rec)
            }
            _ => None,
        };
        Ok(Parent {
            signal,
            sp: get(b"sp").and_then(|f| f.as_i64()).unwrap_or(0),
            du: get(b"du").and_then(|f| f.as_f64()),
            pi: get(b"pi").and_then(|f| f.as_str()).unwrap_or(rec.name()),
            mods,
            fields,
        })
    }
}

/// Move-table index of every base, if the table is consistent with the read.
fn move_index(f: &Field, l_seq: usize) -> Option<(i64, Vec<u32>)> {
    let (sub, n, bytes) = f.as_array()?;
    if !matches!(sub, b'c' | b'C') || n < 2 {
        return None;
    }
    let stride = aux::array_int(sub, bytes, 0);
    let moves = &bytes[1..n];
    if stride <= 0 || moves[0] != 1 {
        return None;
    }
    let idx: Vec<u32> = (0..moves.len() as u32)
        .filter(|&i| moves[i as usize] == 1)
        .collect();
    (idx.len() == l_seq).then_some((stride, idx))
}

/// Build the aux data for segment `start..end` of the parent.
fn segment_aux(rec: &Record, p: &Parent, start: usize, end: usize, s: &mut Scratch) {
    let n = rec.l_seq;
    let len = end - start;
    // Signal coordinates of the segment, relative to the parent's signal.
    let sig = p.signal.as_ref().map(|sg| {
        let (a, b) = match &sg.moves {
            Some((stride, idx)) => (
                stride * idx[start] as i64,
                (end < n).then(|| stride * idx[end] as i64),
            ),
            None => {
                let per_base = (sg.ns - sg.ts) as f64 / n as f64;
                (
                    (start as f64 * per_base) as i64,
                    (end < n).then_some((end as f64 * per_base) as i64),
                )
            }
        };
        let off = sg.ts + a;
        let stop = b.map_or(sg.ns, |b| sg.ts + b);
        (off, (stop - off).max(0))
    });
    let out = &mut s.aux;
    out.clear();
    let (mut has_pi, mut has_sp) = (false, false);
    for f in &p.fields {
        match &f.tag {
            b"qs" if rec.has_qual() => {
                aux::put_f32(out, f.tag, mean_qscore(&rec.qual()[start..end]) as f32)
            }
            b"ns" => match sig {
                Some((_, ns)) => aux::put_int(out, f.tag, ns),
                None => out.extend_from_slice(f.raw),
            },
            b"ts" => {
                if sig.is_some() {
                    aux::put_int(out, f.tag, 0);
                }
            }
            b"du" => match (p.du, &p.signal, sig) {
                (Some(du), Some(sg), Some((_, ns))) if sg.ns > 0 => {
                    aux::put_f32(out, f.tag, (du * ns as f64 / sg.ns as f64) as f32)
                }
                (Some(du), _, _) => aux::put_f32(out, f.tag, (du * len as f64 / n as f64) as f32),
                _ => out.extend_from_slice(f.raw),
            },
            b"pi" => {
                has_pi = true;
                aux::put_str(out, f.tag, p.pi);
            }
            b"sp" => {
                has_sp = true;
                if let Some((off, _)) = sig {
                    aux::put_int(out, f.tag, p.sp + off);
                }
            }
            b"mv" => {
                if let (Some(sg), Some(_)) = (&p.signal, sig)
                    && let Some((stride, idx)) = &sg.moves
                {
                    let (sub, count, bytes) = f.as_array().unwrap();
                    let a = 1 + idx[start] as usize;
                    let b = if end < n {
                        1 + idx[end] as usize
                    } else {
                        count
                    };
                    let mut vals = Vec::with_capacity(b - a + 1);
                    vals.push(*stride as u8);
                    vals.extend_from_slice(&bytes[a..b]);
                    aux::put_array(out, f.tag, sub, vals.len(), &vals);
                }
            }
            b"MM" | b"Mm" => {
                if let Some(mods) = &p.mods {
                    s.mm.clear();
                    s.ml.clear();
                    mods.slice(start, end, &mut s.mm, &mut s.ml);
                    aux::put_str(out, f.tag, &s.mm);
                }
            }
            b"ML" | b"Ml" => {
                if let Some(mods) = &p.mods
                    && mods.has_ml()
                {
                    // Recomputed so the result does not depend on tag order.
                    s.mm.clear();
                    s.ml.clear();
                    mods.slice(start, end, &mut s.mm, &mut s.ml);
                    aux::put_array(out, f.tag, b'C', s.ml.len(), &s.ml);
                }
            }
            b"MN" => {
                if p.mods.is_some() {
                    aux::put_int(out, f.tag, len as i64);
                }
            }
            _ => out.extend_from_slice(f.raw),
        }
    }
    if !has_pi {
        aux::put_str(out, *b"pi", p.pi);
    }
    if !has_sp && let Some((off, _)) = sig {
        aux::put_int(out, *b"sp", p.sp + off);
    }
}

/// Process one record; `raw` includes the 4-byte block_size prefix.
fn process_record(
    raw: &[u8],
    params: &Params,
    out: &mut Vec<u8>,
    stats: &mut Stats,
    s: &mut Scratch,
) -> io::Result<()> {
    let rec = Record::parse(&raw[4..])?;
    rec.check_unaligned()?;
    let n = rec.l_seq;
    stats.reads_in += 1;
    stats.bases_in += n as u64;

    s.gc.clear();
    s.gc.extend((0..n).map(|i| matches!(rec.base(i), 2 | 4) as u8));
    let mut removed = std::mem::take(&mut s.removed);
    gc_regions(&s.gc, params, &mut removed);

    if removed.is_empty() {
        if n >= params.min_length {
            out.extend_from_slice(raw);
            stats.reads_unchanged += 1;
            stats.segments_out += 1;
            stats.bases_out += n as u64;
        } else {
            stats.reads_discarded += 1;
            stats.fragments_too_short += 1;
            stats.bases_too_short += n as u64;
        }
        s.removed = removed;
        return Ok(());
    }

    let parent = Parent::new(&rec)?;
    let mut kept = 0usize;
    let mut start = 0;
    for i in 0..=removed.len() {
        let (end, next) = match removed.get(i) {
            Some(&(a, b)) => {
                stats.gc_regions_removed += 1;
                stats.gc_bases_removed += (b - a) as u64;
                (a, b)
            }
            None => (n, n),
        };
        let len = end - start;
        if len >= params.min_length && len > 0 {
            kept += 1;
            s.name.clear();
            s.name.extend_from_slice(rec.name());
            s.name.extend_from_slice(format!("_part{kept}").as_bytes());
            segment_aux(&rec, &parent, start, end, s);
            bam::push_record(out, &rec, &s.name, start, end, &s.aux)?;
            stats.segments_out += 1;
            stats.bases_out += len as u64;
        } else if len > 0 {
            stats.fragments_too_short += 1;
            stats.bases_too_short += len as u64;
        }
        start = next;
    }
    if kept > 0 {
        stats.reads_split += 1;
    } else {
        stats.reads_discarded += 1;
    }
    s.removed = removed;
    Ok(())
}

/// Process a buffer of complete BAM records into output BAM records.
pub fn process_batch(batch: &[u8], params: &Params) -> io::Result<(Vec<u8>, Stats)> {
    thread_local! {
        static SCRATCH: std::cell::RefCell<Scratch> = std::cell::RefCell::default();
    }
    let mut out = Vec::with_capacity(batch.len() + batch.len() / 8);
    let mut stats = Stats::default();
    SCRATCH.with(|s| {
        let s = &mut s.borrow_mut();
        let mut pos = 0;
        while pos < batch.len() {
            let size = u32::from_le_bytes(batch[pos..pos + 4].try_into().unwrap()) as usize;
            process_record(&batch[pos..pos + 4 + size], params, &mut out, &mut stats, s)?;
            pos += 4 + size;
        }
        Ok((out, stats))
    })
}

/// Length of the longest prefix of `buf` made of complete records.
pub fn complete_prefix(buf: &[u8]) -> usize {
    let mut pos = 0;
    while pos + 4 <= buf.len() {
        let size = u32::from_le_bytes(buf[pos..pos + 4].try_into().unwrap()) as usize;
        if pos + 4 + size > buf.len() {
            break;
        }
        pos += 4 + size;
    }
    pos
}

#[cfg(test)]
mod tests {
    use super::*;

    fn regions(seq: &str, w: usize, t: f64) -> Vec<(usize, usize)> {
        let gc: Vec<u8> = seq
            .bytes()
            .map(|b| matches!(b, b'G' | b'C') as u8)
            .collect();
        let mut out = Vec::new();
        gc_regions(&gc, &Params::new(w, t, 1), &mut out);
        out
    }

    #[test]
    fn threshold_to_count() {
        assert_eq!(Params::new(8, 0.90, 50).min_gc, 8);
        assert_eq!(Params::new(8, 0.875, 50).min_gc, 7);
        assert_eq!(Params::new(10, 0.9, 50).min_gc, 9);
        assert_eq!(Params::new(4, 0.5, 50).min_gc, 2);
    }

    #[test]
    fn detects_and_merges_runs() {
        assert!(regions("AAAAGCGCGCGAAAA", 8, 0.9).is_empty()); // 7 GC
        assert_eq!(regions("AAAAGCGCGCGCAAAA", 8, 0.9), [(4, 12)]);
        // A 12-bp run is removed completely, not just its first 8 bases.
        assert_eq!(regions("AAGGGGCCCCGGGGAA", 8, 0.9), [(2, 14)]);
        // Two runs separated by an A stay separate.
        assert_eq!(regions("GGGGCCCCAGGGGCCCC", 8, 0.9), [(0, 8), (9, 17)]);
        // With a lower threshold, overlapping windows merge across the A.
        assert_eq!(regions("GGGGCCCCAGGGGCCCC", 8, 0.85), [(0, 17)]);
        // Run at the very end of the read.
        assert_eq!(regions("AAAGGGGCCCC", 8, 0.9), [(3, 11)]);
        assert!(regions("GGG", 8, 0.9).is_empty());
    }

    #[test]
    fn qscore_matches_dorado_definition() {
        assert!((mean_qscore(&[20, 20]) - 20.0).abs() < 1e-9);
        let q = mean_qscore(&[10, 30]);
        assert!((q - 12.967_086).abs() < 1e-5, "{q}");
        assert_eq!(mean_qscore(&[]), 0.0);
    }

    #[test]
    fn prefix_of_complete_records() {
        let mut buf = Vec::new();
        buf.extend_from_slice(&3u32.to_le_bytes());
        buf.extend_from_slice(b"abc");
        buf.extend_from_slice(&5u32.to_le_bytes());
        buf.extend_from_slice(b"de");
        assert_eq!(complete_prefix(&buf), 7);
    }
}
