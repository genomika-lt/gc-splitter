//! gc-splitter: split concatenated nanopore reads in unaligned BAM files at
//! GC-rich windows, removing the GC-rich sequence.

mod aux;
mod bam;
mod bgzf;
mod cram;
mod modbase;
mod pool;
mod sam;
mod split;

use std::fs::File;
use std::io::{self, BufReader, BufWriter, Write};
use std::process::ExitCode;
use std::sync::{Arc, mpsc};
use std::thread;

use crate::bam::Header;
use crate::pool::Pool;
use crate::split::{Params, Stats};

const NAME: &str = env!("CARGO_PKG_NAME");
const VERSION: &str = env!("CARGO_PKG_VERSION");
/// Uncompressed bytes of records handed to one worker job.
const BATCH_BYTES: usize = 4 << 20;

const USAGE: &str = "\
Split concatenated nanopore reads in an unaligned BAM at GC-rich windows.

Every window of --window bases with a G/C fraction >= --threshold is GC-rich.
Overlapping or adjacent GC-rich windows are merged and removed; the pieces in
between become new reads named <read>_part<N>. Pieces shorter than
--min-length are discarded. Reads without GC-rich windows are written
unchanged (if long enough).

Usage: gc-splitter -i <in.bam> -o <out.{bam,sam,cram}> [options]

Options:
  -i, --input <FILE>       Input unaligned BAM ('-' for stdin)
  -o, --output <FILE>      Output file ('-' for stdout)
  -O, --output-fmt <FMT>   bam, sam or cram [default: from extension, else bam]
  -w, --window <INT>       Window size in bases [default: 8]
  -T, --threshold <FLOAT>  Minimum G/C fraction of a GC-rich window [default: 0.90]
  -m, --min-length <INT>   Minimum length of an output read [default: 50]
  -s, --stats <FILE>       Write a TSV run summary to FILE
  -t, --threads <INT>      Worker threads [default: all CPUs]
  -l, --level <INT>        Compression level, 0-12 [default: 6]
      --no-pg              Do not add an @PG header line
  -h, --help               Print help
  -V, --version            Print version
";

#[derive(Clone, Copy, PartialEq, Debug)]
enum Format {
    Bam,
    Sam,
    Cram,
}

#[derive(Debug)]
struct Opts {
    input: String,
    output: String,
    format: Format,
    window: usize,
    threshold: f64,
    min_length: usize,
    stats: Option<String>,
    threads: usize,
    level: i32,
    pg: bool,
}

fn parse_args(args: &[String]) -> Result<Option<Opts>, String> {
    let mut input = None;
    let mut output = None;
    let mut format = None;
    let mut window = 8usize;
    let mut threshold = 0.90f64;
    let mut min_length = 50usize;
    let mut stats = None;
    let mut threads = thread::available_parallelism().map_or(1, |n| n.get());
    let mut level = 6i32;
    let mut pg = true;

    fn num<T: std::str::FromStr>(s: String, name: &str) -> Result<T, String> {
        s.parse()
            .map_err(|_| format!("invalid value for {name}: '{s}'"))
    }

    let mut it = args.iter().skip(1);
    while let Some(arg) = it.next() {
        let (key, inline) = match arg.split_once('=') {
            Some((k, v)) if k.starts_with("--") => (k, Some(v.to_string())),
            _ => (arg.as_str(), None),
        };
        let mut value = || -> Result<String, String> {
            inline
                .clone()
                .or_else(|| it.next().cloned())
                .ok_or_else(|| format!("{key} needs a value"))
        };
        match key {
            "-h" | "--help" => {
                print!("{USAGE}");
                return Ok(None);
            }
            "-V" | "--version" => {
                println!("{NAME} {VERSION}");
                return Ok(None);
            }
            "-i" | "--input" => input = Some(value()?),
            "-o" | "--output" => output = Some(value()?),
            "-O" | "--output-fmt" => {
                format = Some(match value()?.to_ascii_lowercase().as_str() {
                    "bam" => Format::Bam,
                    "sam" => Format::Sam,
                    "cram" => Format::Cram,
                    other => return Err(format!("unknown output format '{other}'")),
                })
            }
            "-w" | "--window" => window = num(value()?, key)?,
            "-T" | "--threshold" => threshold = num(value()?, key)?,
            "-m" | "--min-length" => min_length = num(value()?, key)?,
            "-s" | "--stats" => stats = Some(value()?),
            "-t" | "--threads" => threads = num(value()?, key)?,
            "-l" | "--level" => level = num(value()?, key)?,
            "--no-pg" => pg = false,
            _ => return Err(format!("unknown argument '{arg}'")),
        }
    }
    let input = input.ok_or("missing --input")?;
    let output = output.ok_or("missing --output")?;
    if window == 0 {
        return Err("--window must be at least 1".into());
    }
    if !(threshold > 0.0 && threshold <= 1.0) {
        return Err("--threshold must be in (0, 1]".into());
    }
    if !(0..=12).contains(&level) {
        return Err("--level must be between 0 and 12".into());
    }
    let format = format.unwrap_or_else(|| {
        let lower = output.to_ascii_lowercase();
        if lower.ends_with(".sam") {
            Format::Sam
        } else if lower.ends_with(".cram") {
            Format::Cram
        } else {
            Format::Bam
        }
    });
    Ok(Some(Opts {
        input,
        output,
        format,
        window,
        threshold,
        min_length,
        stats,
        threads: threads.max(1),
        level,
        pg,
    }))
}

enum Sink {
    Plain(BufWriter<Box<dyn Write + Send>>, Format),
    Cram(cram::CramSink),
}

/// The output of one worker job.
enum Payload {
    Bytes(Vec<u8>),
    Cram(cram::Chunk),
}

impl Sink {
    fn write(&mut self, data: Payload) -> io::Result<()> {
        match (self, data) {
            (Sink::Plain(w, _), Payload::Bytes(b)) => w.write_all(&b),
            (Sink::Cram(c), Payload::Cram(chunk)) => c.write_chunk(&chunk),
            _ => unreachable!("payload does not match output format"),
        }
    }

    fn finish(self) -> io::Result<()> {
        match self {
            Sink::Plain(mut w, fmt) => {
                if fmt == Format::Bam {
                    w.write_all(&bgzf::EOF_BLOCK)?;
                }
                w.flush()
            }
            Sink::Cram(c) => c.finish(),
        }
    }
}

type JobResult = io::Result<(Payload, Stats)>;

fn ready(v: JobResult) -> mpsc::Receiver<JobResult> {
    let (tx, rx) = mpsc::sync_channel(1);
    let _ = tx.send(v);
    rx
}

fn run(o: &Opts) -> io::Result<Stats> {
    let pool = Arc::new(Pool::new(o.threads));
    let depth = o.threads + 2;

    let input: Box<dyn io::Read + Send> = if o.input == "-" {
        Box::new(io::stdin())
    } else {
        let f = File::open(&o.input)
            .map_err(|e| io::Error::new(e.kind(), format!("cannot open '{}': {e}", o.input)))?;
        Box::new(BufReader::with_capacity(1 << 20, f))
    };
    let mut reader = bgzf::Reader::new(input, Arc::clone(&pool), depth);
    let mut header = Header::read(&mut reader)?;
    if o.pg {
        let cl: Vec<String> = std::env::args().collect();
        header.add_pg(NAME, VERSION, &cl.join(" "));
    }
    let header = Arc::new(header);

    let output: Box<dyn Write + Send> = if o.output == "-" {
        Box::new(io::stdout())
    } else {
        let f = File::create(&o.output)
            .map_err(|e| io::Error::new(e.kind(), format!("cannot create '{}': {e}", o.output)))?;
        Box::new(f)
    };

    // Writer thread: consumes job results in submission order.
    let (wtx, wrx) = mpsc::sync_channel::<mpsc::Receiver<JobResult>>(depth);
    let fmt = o.format;
    let sink_header = Arc::clone(&header);
    let writer = thread::spawn(move || -> io::Result<Stats> {
        let mut sink = match fmt {
            Format::Cram => Sink::Cram(cram::CramSink::new(
                Box::new(BufWriter::with_capacity(1 << 20, output)),
                &sink_header,
            )?),
            _ => Sink::Plain(BufWriter::with_capacity(1 << 20, output), fmt),
        };
        let mut total = Stats::default();
        for job in wrx {
            let (payload, stats) = job
                .recv()
                .map_err(|_| io::Error::other("worker thread failed"))??;
            total.add(&stats);
            sink.write(payload)?;
        }
        sink.finish()?;
        Ok(total)
    });

    let header_bytes = match fmt {
        Format::Bam => Some(bgzf::compress(&header.to_bam(), o.level)),
        Format::Sam => Some(sam::header_text(&header)),
        Format::Cram => None,
    };
    let mut send_failed = false;
    if let Some(b) = header_bytes {
        send_failed = wtx
            .send(ready(Ok((Payload::Bytes(b), Stats::default()))))
            .is_err();
    }

    let params = Arc::new(Params::new(o.window, o.threshold, o.min_length));
    let level = o.level;
    let mut carry: Vec<u8> = Vec::new();
    let mut read_err = None;
    while !send_failed {
        let mut eof = false;
        while carry.len() < BATCH_BYTES {
            match reader.next_chunk() {
                Ok(Some(c)) if carry.is_empty() => carry = c,
                Ok(Some(c)) => carry.extend_from_slice(&c),
                Ok(None) => {
                    eof = true;
                    break;
                }
                Err(e) => {
                    read_err = Some(e);
                    eof = true;
                    break;
                }
            }
        }
        let cut = split::complete_prefix(&carry);
        let rest = carry.split_off(cut);
        let batch = std::mem::replace(&mut carry, rest);
        if !batch.is_empty() {
            let (params, header) = (Arc::clone(&params), Arc::clone(&header));
            let job = pool.submit(move || -> JobResult {
                let (records, stats) = split::process_batch(&batch, &params)?;
                let payload = match fmt {
                    Format::Bam => Payload::Bytes(bgzf::compress(&records, level)),
                    Format::Sam => Payload::Bytes(sam::records_to_sam(&records, &header)?),
                    Format::Cram => Payload::Cram(cram::encode(&records, level)?),
                };
                Ok((payload, stats))
            });
            send_failed = wtx.send(job).is_err();
        }
        if eof {
            if read_err.is_none() && !carry.is_empty() {
                read_err = Some(bam::invalid("input BAM ends in the middle of a record"));
            }
            break;
        }
    }
    drop(wtx);
    let written = writer
        .join()
        .unwrap_or_else(|_| Err(io::Error::other("writer thread panicked")));
    if let Some(e) = read_err {
        return Err(e);
    }
    written
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().collect();
    let opts = match parse_args(&args) {
        Ok(Some(o)) => o,
        Ok(None) => return ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("{NAME}: {e}\nTry '{NAME} --help' for more information.");
            return ExitCode::from(2);
        }
    };
    match run(&opts) {
        Ok(stats) => {
            eprintln!(
                "{NAME}: {} reads in, {} split, {} unchanged, {} discarded; {} reads out ({} bp); {} GC-rich regions removed ({} bp)",
                stats.reads_in,
                stats.reads_split,
                stats.reads_unchanged,
                stats.reads_discarded,
                stats.segments_out,
                stats.bases_out,
                stats.gc_regions_removed,
                stats.gc_bases_removed,
            );
            if let Some(path) = &opts.stats
                && let Err(e) = std::fs::write(path, stats.tsv())
            {
                eprintln!("{NAME}: error: cannot write stats to '{path}': {e}");
                return ExitCode::FAILURE;
            }
            ExitCode::SUCCESS
        }
        Err(e) => {
            if e.kind() == io::ErrorKind::BrokenPipe {
                return ExitCode::SUCCESS;
            }
            eprintln!("{NAME}: error: {e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(s: &str) -> Vec<String> {
        std::iter::once("gc-splitter")
            .chain(s.split_whitespace())
            .map(String::from)
            .collect()
    }

    /// BAM output decodes (with our own reader) to the golden SAM records.
    #[test]
    fn bam_output_roundtrip() {
        let dir = std::env::temp_dir().join(format!("gc-splitter-unit-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let out = dir.join("edge.bam");
        let input = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/edge.bam");
        let o = parse_args(&args(&format!(
            "-i {input} -o {} --no-pg -t 2",
            out.display()
        )))
        .unwrap()
        .unwrap();
        run(&o).unwrap();

        let bytes = std::fs::read(&out).unwrap();
        assert!(bytes.ends_with(&bgzf::EOF_BLOCK));
        let pool = Arc::new(Pool::new(1));
        let mut r = bgzf::Reader::new(Box::new(io::Cursor::new(bytes)), pool, 2);
        let header = Header::read(&mut r).unwrap();
        let mut records = Vec::new();
        io::Read::read_to_end(&mut r, &mut records).unwrap();
        let mut sam_text = sam::header_text(&header);
        sam_text.extend(sam::records_to_sam(&records, &header).unwrap());
        let golden = std::fs::read(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/data/edge.expected.sam"
        ))
        .unwrap();
        assert_eq!(
            String::from_utf8(sam_text).unwrap(),
            String::from_utf8(golden).unwrap()
        );
    }

    #[test]
    fn cli_defaults_and_formats() {
        let o = parse_args(&args("-i a.bam -o b.sam")).unwrap().unwrap();
        assert_eq!((o.window, o.threshold, o.min_length), (8, 0.9, 50));
        assert_eq!(o.format, Format::Sam);
        let o = parse_args(&args("-i a.bam -o - --min-length=10 -O sam -T 0.75"))
            .unwrap()
            .unwrap();
        assert_eq!(
            (o.format, o.min_length, o.threshold),
            (Format::Sam, 10, 0.75)
        );
        assert!(parse_args(&args("-i a.bam")).is_err());
        assert!(parse_args(&args("-i a -o b -T 1.5")).is_err());
        assert!(parse_args(&args("-i a -o b --bogus")).is_err());
    }
}
