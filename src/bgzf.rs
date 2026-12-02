//! BGZF (blocked gzip) reading and writing, parallelised over a thread pool.

use std::cell::RefCell;
use std::io::{self, Read};
use std::sync::{Arc, mpsc};
use std::thread;

use libdeflater::{CompressionLvl, Compressor, Decompressor};

use crate::pool::Pool;

/// Largest uncompressed payload per block (same as htslib).
pub const MAX_BLOCK_DATA: usize = 0xff00;
const MAX_BLOCK_SIZE: usize = 0x10000;
const HEADER_LEN: usize = 18;
const FOOTER_LEN: usize = 8;
/// Number of BGZF blocks decompressed per pool job.
const BLOCKS_PER_JOB: usize = 64;

/// The standard 28-byte BGZF end-of-file marker block.
pub const EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Fill `buf` completely; returns false on a clean EOF before the first byte.
fn read_exact_or_eof(r: &mut impl Read, buf: &mut [u8]) -> io::Result<bool> {
    let mut filled = 0;
    while filled < buf.len() {
        match r.read(&mut buf[filled..]) {
            Ok(0) if filled == 0 => return Ok(false),
            Ok(0) => return Err(invalid("truncated BGZF block")),
            Ok(n) => filled += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(true)
}

/// Read one raw (still compressed) BGZF block. `None` at end of stream.
fn read_raw_block(r: &mut impl Read) -> io::Result<Option<Vec<u8>>> {
    let mut header = [0u8; HEADER_LEN];
    if !read_exact_or_eof(r, &mut header)? {
        return Ok(None);
    }
    if header[0] != 0x1f || header[1] != 0x8b || header[2] != 8 || header[3] & 4 == 0 {
        return Err(invalid(
            "input is not BGZF-compressed (expected a BAM file)",
        ));
    }
    let xlen = u16::from_le_bytes([header[10], header[11]]) as usize;
    if xlen < 6 {
        return Err(invalid("gzip block without BGZF 'BC' field"));
    }
    // The extra field may hold subfields other than BC; read it whole.
    let mut extra = vec![0u8; xlen];
    extra[..6].copy_from_slice(&header[12..18]);
    r.read_exact(&mut extra[6..])?;
    let mut bsize = None;
    let mut i = 0;
    while i + 4 <= xlen {
        let slen = u16::from_le_bytes([extra[i + 2], extra[i + 3]]) as usize;
        if extra[i] == b'B' && extra[i + 1] == b'C' && slen == 2 && i + 6 <= xlen {
            bsize = Some(u16::from_le_bytes([extra[i + 4], extra[i + 5]]) as usize + 1);
        }
        i += 4 + slen;
    }
    let total = bsize.ok_or_else(|| invalid("gzip block without BGZF 'BC' field"))?;
    if total < 12 + xlen + FOOTER_LEN {
        return Err(invalid("corrupt BGZF block size"));
    }
    let mut block = Vec::with_capacity(total);
    block.extend_from_slice(&header[..12]);
    block.extend_from_slice(&extra);
    let have = block.len();
    block.resize(total, 0);
    r.read_exact(&mut block[have..])?;
    Ok(Some(block))
}

fn inflate_block(d: &mut Decompressor, block: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
    let xlen = u16::from_le_bytes([block[10], block[11]]) as usize;
    let n = block.len();
    let cdata = &block[12 + xlen..n - FOOTER_LEN];
    let crc = u32::from_le_bytes(block[n - 8..n - 4].try_into().unwrap());
    let isize = u32::from_le_bytes(block[n - 4..].try_into().unwrap()) as usize;
    let start = out.len();
    out.resize(start + isize, 0);
    let got = d
        .deflate_decompress(cdata, &mut out[start..])
        .map_err(|e| invalid(format!("BGZF decompression failed: {e:?}")))?;
    if got != isize || libdeflater::crc32(&out[start..]) != crc {
        return Err(invalid("BGZF block checksum mismatch (corrupt input)"));
    }
    Ok(())
}

type Chunk = io::Result<Vec<u8>>;

/// Decompresses a BGZF stream on a pool, yielding data in order.
pub struct Reader {
    rx: mpsc::Receiver<mpsc::Receiver<Chunk>>,
    cur: Vec<u8>,
    pos: usize,
    done: bool,
}

impl Reader {
    pub fn new(mut input: Box<dyn Read + Send>, pool: Arc<Pool>, depth: usize) -> Self {
        let (tx, rx) = mpsc::sync_channel(depth.max(2));
        thread::spawn(move || {
            loop {
                let mut blocks = Vec::with_capacity(BLOCKS_PER_JOB);
                let mut err = None;
                while blocks.len() < BLOCKS_PER_JOB {
                    match read_raw_block(&mut input) {
                        Ok(Some(b)) => blocks.push(b),
                        Ok(None) => break,
                        Err(e) => {
                            err = Some(e);
                            break;
                        }
                    }
                }
                let last = blocks.len() < BLOCKS_PER_JOB || err.is_some();
                if !blocks.is_empty() {
                    let job = pool.submit(move || {
                        let mut d = Decompressor::new();
                        let mut out = Vec::with_capacity(blocks.len() * MAX_BLOCK_SIZE);
                        for b in &blocks {
                            inflate_block(&mut d, b, &mut out)?;
                        }
                        Ok(out)
                    });
                    if tx.send(job).is_err() {
                        return;
                    }
                }
                if let Some(e) = err {
                    let (etx, erx) = mpsc::sync_channel(1);
                    let _ = etx.send(Err(e));
                    let _ = tx.send(erx);
                }
                if last {
                    return;
                }
            }
        });
        Reader {
            rx,
            cur: Vec::new(),
            pos: 0,
            done: false,
        }
    }

    /// Next piece of decompressed data, `None` at end of stream.
    pub fn next_chunk(&mut self) -> io::Result<Option<Vec<u8>>> {
        if self.pos < self.cur.len() {
            let rest = self.cur.split_off(self.pos);
            self.cur.clear();
            self.pos = 0;
            return Ok(Some(rest));
        }
        if self.done {
            return Ok(None);
        }
        match self.rx.recv() {
            Ok(job) => match job.recv() {
                Ok(chunk) => chunk.map(Some),
                Err(_) => Err(invalid("decompression worker failed")),
            },
            Err(_) => {
                self.done = true;
                Ok(None)
            }
        }
    }
}

impl Read for Reader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        while self.pos >= self.cur.len() {
            match self.next_chunk()? {
                Some(c) => {
                    self.cur = c;
                    self.pos = 0;
                }
                None => return Ok(0),
            }
        }
        let n = buf.len().min(self.cur.len() - self.pos);
        buf[..n].copy_from_slice(&self.cur[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}

thread_local! {
    static COMPRESSOR: RefCell<Option<(i32, Compressor)>> = const { RefCell::new(None) };
}

pub fn with_compressor<T>(level: i32, f: impl FnOnce(&mut Compressor) -> T) -> T {
    COMPRESSOR.with(|c| {
        let mut c = c.borrow_mut();
        if c.as_ref().map(|(l, _)| *l) != Some(level) {
            let lvl = CompressionLvl::new(level).unwrap_or_default();
            *c = Some((level, Compressor::new(lvl)));
        }
        f(&mut c.as_mut().unwrap().1)
    })
}

fn push_block(out: &mut Vec<u8>, cdata: &[u8], raw: &[u8]) {
    let bsize = (HEADER_LEN + cdata.len() + FOOTER_LEN - 1) as u16;
    out.extend_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0,
    ]);
    out.extend_from_slice(&bsize.to_le_bytes());
    out.extend_from_slice(cdata);
    out.extend_from_slice(&libdeflater::crc32(raw).to_le_bytes());
    out.extend_from_slice(&(raw.len() as u32).to_le_bytes());
}

/// Compress `data` into a sequence of complete BGZF blocks.
pub fn compress(data: &[u8], level: i32) -> Vec<u8> {
    let mut out = Vec::with_capacity(data.len() / 3 + 64);
    let mut buf = vec![0u8; MAX_BLOCK_SIZE - HEADER_LEN - FOOTER_LEN];
    for raw in data.chunks(MAX_BLOCK_DATA) {
        let n = with_compressor(level, |c| c.deflate_compress(raw, &mut buf).ok());
        let n = match n {
            Some(n) => n,
            // Incompressible data that does not fit: store it uncompressed.
            None => with_compressor(0, |c| c.deflate_compress(raw, &mut buf))
                .expect("stored deflate block always fits"),
        };
        push_block(&mut out, &buf[..n], raw);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip() {
        let data: Vec<u8> = (0..300_000u32).map(|i| (i * 7 % 251) as u8).collect();
        let mut stream = compress(&data, 6);
        stream.extend_from_slice(&EOF_BLOCK);
        let pool = Arc::new(Pool::new(2));
        let mut r = Reader::new(Box::new(io::Cursor::new(stream)), pool, 4);
        let mut back = Vec::new();
        r.read_to_end(&mut back).unwrap();
        assert_eq!(back, data);
    }

    #[test]
    fn rejects_plain_data() {
        let mut c = io::Cursor::new(b"@HD\tVN:1.6\n".repeat(4));
        assert!(read_raw_block(&mut c).is_err());
    }
}
