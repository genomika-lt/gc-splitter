//! A minimal CRAM 3.0 writer for unaligned reads.
//!
//! Every data series is stored in its own external block (gzip-compressed
//! when that helps), records are "detached", and tags are kept byte-for-byte
//! (including `RG`), so no reference sequence is ever needed. Containers are
//! encoded on worker threads; only the small container and slice headers that
//! carry the global record counter are written by the output thread.

use std::io::{self, Write};

use crate::aux;
use crate::bam::{Header, NT16, Record};
use crate::bgzf::with_compressor;

// Block content types.
const FILE_HEADER: u8 = 0;
const COMPRESSION_HEADER: u8 = 1;
const SLICE_HEADER: u8 = 2;
const EXTERNAL: u8 = 4;
const CORE: u8 = 5;

// Block compression methods.
const RAW: u8 = 0;
const GZIP: u8 = 1;

// Codec ids.
const E_EXTERNAL: i32 = 1;
const E_BYTE_ARRAY_LEN: i32 = 4;
const E_BYTE_ARRAY_STOP: i32 = 5;

/// Data series, each stored in the external block with id = index + 1.
const SERIES: [&[u8; 2]; 13] = [
    b"BF", b"CF", b"RL", b"AP", b"RG", b"RN", b"MF", b"NS", b"NP", b"TS", b"TL", b"BA", b"QS",
];
const BF: usize = 0;
const CF: usize = 1;
const RL: usize = 2;
const AP: usize = 3;
const RG: usize = 4;
const RN: usize = 5;
const MF: usize = 6;
const NS: usize = 7;
const NP: usize = 8;
const TS: usize = 9;
const TL: usize = 10;
const BA: usize = 11;
const QS: usize = 12;
/// External block ids for tags start here.
const TAG_BLOCK_BASE: i32 = 100;

// CRAM record flags.
const CF_QUAL_ARRAY: i32 = 0x1;
const CF_DETACHED: i32 = 0x2;
const CF_NO_SEQ: i32 = 0x8;

/// The CRAM 3.0 end-of-file container.
const EOF_CONTAINER: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];

pub fn itf8(out: &mut Vec<u8>, v: i32) {
    let v = v as u32;
    if v < 0x80 {
        out.push(v as u8);
    } else if v < 0x4000 {
        out.extend_from_slice(&[0x80 | (v >> 8) as u8, v as u8]);
    } else if v < 0x20_0000 {
        out.extend_from_slice(&[0xc0 | (v >> 16) as u8, (v >> 8) as u8, v as u8]);
    } else if v < 0x1000_0000 {
        out.extend_from_slice(&[
            0xe0 | (v >> 24) as u8,
            (v >> 16) as u8,
            (v >> 8) as u8,
            v as u8,
        ]);
    } else {
        out.extend_from_slice(&[
            0xf0 | ((v >> 28) & 0x0f) as u8,
            (v >> 20) as u8,
            (v >> 12) as u8,
            (v >> 4) as u8,
            (v & 0x0f) as u8,
        ]);
    }
}

pub fn ltf8(out: &mut Vec<u8>, v: u64) {
    // Number of bytes needed and the marker for the first byte.
    let (n, marker): (usize, u8) = match v {
        0..0x80 => (1, 0x00),
        0x80..0x4000 => (2, 0x80),
        0x4000..0x20_0000 => (3, 0xc0),
        0x20_0000..0x1000_0000 => (4, 0xe0),
        0x1000_0000..0x8_0000_0000 => (5, 0xf0),
        0x8_0000_0000..0x400_0000_0000 => (6, 0xf8),
        0x400_0000_0000..0x2_0000_0000_0000 => (7, 0xfc),
        0x2_0000_0000_0000..0x100_0000_0000_0000 => (8, 0xfe),
        _ => (9, 0xff),
    };
    if n == 9 {
        out.push(0xff);
        out.extend_from_slice(&v.to_be_bytes());
        return;
    }
    let bytes = v.to_be_bytes();
    let mut first = bytes[8 - n];
    first |= marker;
    out.push(first);
    out.extend_from_slice(&bytes[9 - n..]);
}

fn push_block(out: &mut Vec<u8>, ctype: u8, id: i32, raw: &[u8], level: Option<i32>) {
    let mut gz = None;
    if let Some(level) = level
        && raw.len() > 64
    {
        gz = with_compressor(level, |c| {
            let mut buf = vec![0u8; c.gzip_compress_bound(raw.len())];
            c.gzip_compress(raw, &mut buf).ok().map(|n| {
                buf.truncate(n);
                buf
            })
        })
        .filter(|z| z.len() < raw.len());
    }
    let start = out.len();
    let (method, data) = match &gz {
        Some(z) => (GZIP, z.as_slice()),
        None => (RAW, raw),
    };
    out.push(method);
    out.push(ctype);
    itf8(out, id);
    itf8(out, data.len() as i32);
    itf8(out, raw.len() as i32);
    out.extend_from_slice(data);
    let crc = libdeflater::crc32(&out[start..]);
    out.extend_from_slice(&crc.to_le_bytes());
}

fn encoding(out: &mut Vec<u8>, codec: i32, params: &[u8]) {
    itf8(out, codec);
    itf8(out, params.len() as i32);
    out.extend_from_slice(params);
}

fn external(id: i32) -> Vec<u8> {
    let mut p = Vec::new();
    itf8(&mut p, id);
    let mut e = Vec::new();
    encoding(&mut e, E_EXTERNAL, &p);
    e
}

/// A map: byte size, entry count, then the entries.
fn push_map(out: &mut Vec<u8>, n: usize, entries: &[u8]) {
    let mut body = Vec::new();
    itf8(&mut body, n as i32);
    body.extend_from_slice(entries);
    itf8(out, body.len() as i32);
    out.extend_from_slice(&body);
}

/// One encoded container, minus the parts that need the global record counter.
pub struct Chunk {
    comp_block: Vec<u8>,
    data_blocks: Vec<u8>,
    block_ids: Vec<i32>,
    nrec: usize,
    bases: u64,
}

/// Encode a buffer of BAM records as the blocks of one CRAM container.
pub fn encode(batch: &[u8], level: i32) -> io::Result<Chunk> {
    let mut series: Vec<Vec<u8>> = vec![Vec::new(); SERIES.len()];
    let mut tag_keys: Vec<i32> = Vec::new();
    let mut tag_data: Vec<Vec<u8>> = Vec::new();
    let mut lines: Vec<Vec<u8>> = Vec::new();
    let mut line = Vec::new();
    let (mut nrec, mut bases) = (0usize, 0u64);

    let mut pos = 0;
    while pos < batch.len() {
        let size = u32::from_le_bytes(batch[pos..pos + 4].try_into().unwrap()) as usize;
        let rec = Record::parse(&batch[pos + 4..pos + 4 + size])?;
        pos += 4 + size;
        nrec += 1;
        bases += rec.l_seq as u64;

        let flag = rec.flag();
        let mut cf = CF_DETACHED;
        if rec.has_qual() {
            cf |= CF_QUAL_ARRAY;
        }
        if rec.l_seq == 0 {
            cf |= CF_NO_SEQ;
        }
        itf8(&mut series[BF], flag as i32);
        itf8(&mut series[CF], cf);
        itf8(&mut series[RL], rec.l_seq as i32);
        itf8(&mut series[AP], rec.pos() + 1);
        itf8(&mut series[RG], -1);
        series[RN].extend_from_slice(rec.name());
        series[RN].push(0);
        let mf = (flag & 0x20 != 0) as i32 | ((flag & 0x8 != 0) as i32) << 1;
        itf8(&mut series[MF], mf);
        itf8(&mut series[NS], rec.next_ref_id());
        itf8(&mut series[NP], rec.next_pos() + 1);
        itf8(&mut series[TS], rec.tlen());

        let fields = aux::parse(rec.aux())?;
        line.clear();
        for f in &fields {
            line.extend_from_slice(&[f.tag[0], f.tag[1], f.ty]);
        }
        let tl = match lines.iter().position(|l| *l == line) {
            Some(i) => i,
            None => {
                lines.push(line.clone());
                lines.len() - 1
            }
        };
        itf8(&mut series[TL], tl as i32);
        for f in &fields {
            let key = (f.tag[0] as i32) << 16 | (f.tag[1] as i32) << 8 | f.ty as i32;
            let i = match tag_keys.iter().position(|&k| k == key) {
                Some(i) => i,
                None => {
                    tag_keys.push(key);
                    tag_data.push(Vec::new());
                    tag_keys.len() - 1
                }
            };
            itf8(&mut tag_data[i], f.val.len() as i32);
            tag_data[i].extend_from_slice(f.val);
        }

        if rec.l_seq > 0 {
            series[BA].extend((0..rec.l_seq).map(|i| NT16[rec.base(i) as usize]));
            if rec.has_qual() {
                series[QS].extend_from_slice(rec.qual());
            }
        }
    }

    // Compression header: preservation map, data series and tag encodings.
    let mut td = Vec::new();
    for l in &lines {
        td.extend_from_slice(l);
        td.push(0);
    }
    let mut pm = Vec::new();
    pm.extend_from_slice(b"RN\x01AP\x00RR\x00SM");
    pm.extend_from_slice(&[0x1b; 5]);
    pm.extend_from_slice(b"TD");
    itf8(&mut pm, td.len() as i32);
    pm.extend_from_slice(&td);

    let mut ds = Vec::new();
    for (i, key) in SERIES.iter().enumerate() {
        ds.extend_from_slice(*key);
        let id = i as i32 + 1;
        if i == RN {
            let mut p = vec![0u8];
            itf8(&mut p, id);
            encoding(&mut ds, E_BYTE_ARRAY_STOP, &p);
        } else {
            ds.extend_from_slice(&external(id));
        }
    }

    let mut tm = Vec::new();
    for (i, &key) in tag_keys.iter().enumerate() {
        itf8(&mut tm, key);
        let id = TAG_BLOCK_BASE + i as i32;
        let mut p = external(id);
        p.extend_from_slice(&external(id));
        encoding(&mut tm, E_BYTE_ARRAY_LEN, &p);
    }

    let mut comp = Vec::new();
    push_map(&mut comp, 5, &pm);
    push_map(&mut comp, SERIES.len(), &ds);
    push_map(&mut comp, tag_keys.len(), &tm);
    let mut comp_block = Vec::new();
    push_block(&mut comp_block, COMPRESSION_HEADER, 0, &comp, None);

    let mut data_blocks = Vec::new();
    let mut block_ids = vec![0];
    push_block(&mut data_blocks, CORE, 0, &[], None);
    for (i, raw) in series.iter().enumerate() {
        let id = i as i32 + 1;
        block_ids.push(id);
        push_block(&mut data_blocks, EXTERNAL, id, raw, Some(level));
    }
    for (i, raw) in tag_data.iter().enumerate() {
        let id = TAG_BLOCK_BASE + i as i32;
        block_ids.push(id);
        push_block(&mut data_blocks, EXTERNAL, id, raw, Some(level));
    }
    Ok(Chunk {
        comp_block,
        data_blocks,
        block_ids,
        nrec,
        bases,
    })
}

#[allow(clippy::too_many_arguments)]
fn container_header(
    out: &mut Vec<u8>,
    len: usize,
    ref_id: i32,
    nrec: usize,
    counter: u64,
    bases: u64,
    nblocks: usize,
    landmarks: &[i32],
) {
    let start = out.len();
    out.extend_from_slice(&(len as i32).to_le_bytes());
    itf8(out, ref_id);
    itf8(out, 0); // alignment start
    itf8(out, 0); // alignment span
    itf8(out, nrec as i32);
    ltf8(out, counter);
    ltf8(out, bases);
    itf8(out, nblocks as i32);
    itf8(out, landmarks.len() as i32);
    for &l in landmarks {
        itf8(out, l);
    }
    let crc = libdeflater::crc32(&out[start..]);
    out.extend_from_slice(&crc.to_le_bytes());
}

pub struct CramSink {
    out: Box<dyn Write + Send>,
    counter: u64,
}

impl CramSink {
    pub fn new(mut out: Box<dyn Write + Send>, h: &Header) -> io::Result<Self> {
        let mut def = b"CRAM\x03\x00".to_vec();
        let mut id = [0u8; 20];
        id[..11].copy_from_slice(b"gc-splitter");
        def.extend_from_slice(&id);
        out.write_all(&def)?;

        let text = crate::sam::header_text(h);
        let mut raw = (text.len() as i32).to_le_bytes().to_vec();
        raw.extend_from_slice(&text);
        let mut block = Vec::new();
        push_block(&mut block, FILE_HEADER, 0, &raw, None);
        let mut c = Vec::new();
        container_header(&mut c, block.len(), 0, 0, 0, 0, 1, &[]);
        out.write_all(&c)?;
        out.write_all(&block)?;
        Ok(CramSink { out, counter: 0 })
    }

    pub fn write_chunk(&mut self, chunk: &Chunk) -> io::Result<()> {
        if chunk.nrec == 0 {
            return Ok(());
        }
        let mut sh = Vec::new();
        itf8(&mut sh, -1); // reference sequence id: unmapped
        itf8(&mut sh, 0);
        itf8(&mut sh, 0);
        itf8(&mut sh, chunk.nrec as i32);
        ltf8(&mut sh, self.counter);
        itf8(&mut sh, chunk.block_ids.len() as i32);
        itf8(&mut sh, chunk.block_ids.len() as i32);
        for &id in &chunk.block_ids {
            itf8(&mut sh, id);
        }
        itf8(&mut sh, -1); // no embedded reference
        sh.extend_from_slice(&[0u8; 16]); // reference MD5: none
        let mut slice_block = Vec::new();
        push_block(&mut slice_block, SLICE_HEADER, 0, &sh, None);

        let len = chunk.comp_block.len() + slice_block.len() + chunk.data_blocks.len();
        let nblocks = 2 + chunk.block_ids.len();
        let mut c = Vec::new();
        container_header(
            &mut c,
            len,
            -1,
            chunk.nrec,
            self.counter,
            chunk.bases,
            nblocks,
            &[chunk.comp_block.len() as i32],
        );
        self.out.write_all(&c)?;
        self.out.write_all(&chunk.comp_block)?;
        self.out.write_all(&slice_block)?;
        self.out.write_all(&chunk.data_blocks)?;
        self.counter += chunk.nrec as u64;
        Ok(())
    }

    pub fn finish(mut self) -> io::Result<()> {
        self.out.write_all(&EOF_CONTAINER)?;
        self.out.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn itf8_encoding() {
        let enc = |v| {
            let mut o = Vec::new();
            itf8(&mut o, v);
            o
        };
        assert_eq!(enc(0), [0]);
        assert_eq!(enc(127), [0x7f]);
        assert_eq!(enc(128), [0x80, 0x80]);
        assert_eq!(enc(0x3fff), [0xbf, 0xff]);
        assert_eq!(enc(0x4000), [0xc0, 0x40, 0x00]);
        assert_eq!(enc(-1), [0xff, 0xff, 0xff, 0xff, 0x0f]);
    }

    #[test]
    fn ltf8_encoding() {
        let enc = |v| {
            let mut o = Vec::new();
            ltf8(&mut o, v);
            o
        };
        assert_eq!(enc(0), [0]);
        assert_eq!(enc(0x80), [0x80, 0x80]);
        assert_eq!(enc(0x4000), [0xc0, 0x40, 0x00]);
        assert_eq!(enc(0x1000_0000), [0xf0, 0x10, 0x00, 0x00, 0x00]);
        assert_eq!(enc(u64::MAX).len(), 9);
    }
}
