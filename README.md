# gc-splitter

Split concatenated nanopore reads in an unaligned BAM (uBAM) at GC-rich linker
sequences, and remove the linkers.

`gc-splitter` scans each read for GC-rich windows (by default 8 bases that are
all G or C), cuts them out, and writes the pieces in between as new reads. The
tags that depend on the read's sequence or signal are recalculated, so the
output can go straight to alignment, modified-base calling or QC.

- Fast: about 8 s for a 1 GB uBAM (1.5 M reads) on 8 cores, about 100× faster
  than the original Python/pysam script (23× on a single core).
- One dependency ([libdeflate](https://github.com/ebiggers/libdeflate), compiled
  in); BAM, SAM and CRAM are read and written by the tool itself.
- Static binaries for Linux and macOS (x86_64 and arm64), and a Docker image.

## How reads are split

```
          <read>_part1                <read>_part2                   <read>_part3
         ┌─────────────┐            ┌─────────────────┐            ┌────────────┐
read     ACTAGT...TTAAT GGGGCCCCGC ATTACT...TACTTATAA CCGGGGCCCC TTAGTA...ATGAC
                        └removed─┘                   └removed─┘
```

1. Every window of `--window` bases whose G/C fraction is at least
   `--threshold` is GC-rich. With the defaults (8, 0.90) that means 8 G/C bases
   in a row; 7 of 8 (0.875) is not enough. Only `G` and `C` count as G/C.
2. GC-rich windows that overlap or touch are merged, and the whole merged
   region is removed. A run of 12 G/C bases is removed completely.
3. The pieces between removed regions become reads named
   `<read>_part1`, `<read>_part2`, … in read order. Pieces shorter than
   `--min-length` are discarded and are not numbered.
4. Reads without a GC-rich window are written unchanged, byte for byte, if
   they are at least `--min-length` long.

Input must be unaligned: every record must have the unmapped flag (4), no
CIGAR, and must not be secondary or supplementary.

## Install

**Binaries:** download the archive for your platform from the
[releases page](https://github.com/jsimonas/gc-splitter/releases). The Linux
binaries are fully static and run on any distribution.

**Docker:**

```sh
docker run --rm -v "$PWD":/data -w /data ghcr.io/jsimonas/gc-splitter:latest \
    -i reads.bam -o reads.split.bam
```

**From source** (Rust 1.88 or newer and a C compiler):

```sh
cargo install --git https://github.com/jsimonas/gc-splitter
```

## Usage

```sh
gc-splitter -i reads.bam -o reads.split.bam --stats reads.split.tsv
gc-splitter -i reads.bam -o reads.split.cram          # CRAM, no reference needed
samtools view -b ... | gc-splitter -i - -o - -O sam | ...
```

| Option | Default | |
|---|---|---|
| `-i, --input FILE` | | Input unaligned BAM, `-` for stdin |
| `-o, --output FILE` | | Output file, `-` for stdout |
| `-O, --output-fmt FMT` | from extension, else `bam` | `bam`, `sam` or `cram` |
| `-w, --window INT` | 8 | Window size in bases |
| `-T, --threshold FLOAT` | 0.90 | Minimum G/C fraction of a GC-rich window |
| `-m, --min-length INT` | 50 | Minimum length of an output read |
| `-s, --stats FILE` | | Write a TSV run summary |
| `-t, --threads INT` | all CPUs | Worker threads |
| `-l, --level INT` | 6 | Compression level (0–12) |
| `--no-pg` | | Do not add an `@PG` header line |

Output is identical for any number of threads. A one-line summary goes to stderr.

## Output records

Split reads keep everything of the original read (flag, MAPQ, read group and
all other tags) except the fields below, which are recalculated for each piece.
Unchanged reads are copied as they are.

| Tag | In split reads |
|---|---|
| name | `<read>_part<N>` |
| `qs` | Recalculated from the piece's base qualities as dorado does: Phred of the mean error probability. Kept from the original read if the read has no qualities. |
| `pi` | ID of the read the piece came from. If that read was itself split by dorado and already has a `pi`, that value is kept, so `pi` always names the original signal read. Added if missing. |
| `sp` | Start of the piece in the `pi` read's raw signal (samples): original `sp` (or 0) + original `ts` + the piece's offset. Added if missing. Omitted when the read has no `ns`. |
| `ns` | Number of signal samples in the piece. |
| `ts` | 0: the piece starts at its first base. |
| `mv` | The piece's part of the move table, with the original stride. |
| `du` | Duration scaled by the piece's share of the samples (or bases, without `ns`). |
| `MM`, `ML`, `MN` | Base-modification calls inside the piece, re-indexed to the piece; calls in removed regions are dropped. |

Signal coordinates are exact when the read has a move table (`mv`) that
matches its sequence. Without one, they are estimated by assuming the samples
are spread evenly over the bases. This follows dorado's own conventions for
split reads, so tools that use `pi`, `sp` and `ns` to find a read's signal in
POD5 files also work on gc-splitter output.

## Run summary (`--stats`)

A two-line TSV (header and values):

| Column | Meaning |
|---|---|
| `reads_in`, `bases_in` | Input reads and bases |
| `reads_unchanged` | Reads with no GC-rich window, written unchanged |
| `reads_split` | Reads with at least one GC-rich region and at least one piece kept |
| `reads_discarded` | Reads that produced no output |
| `segments_out`, `bases_out` | Records and bases written |
| `gc_regions_removed`, `gc_bases_removed` | Removed GC-rich regions and their bases |
| `fragments_too_short`, `bases_too_short` | Pieces (and unchanged reads) shorter than `--min-length` |

`bases_in = bases_out + gc_bases_removed + bases_too_short`.

## Differences from `split_bam_gc_length.py`

`gc-splitter` replaces an earlier pysam script and deliberately differs from it:

- The GC-rich sequence is removed. The script cut at the start of the window
  and left the GC-rich bases at the start of the next piece.
- Split and unchanged reads are treated the same way: split reads keep their
  flag, MAPQ and modification tags. The script set flag 4 and MAPQ 255 and
  dropped `MM`/`ML`.
- `pi` and `sp` are set, `ts` is 0 and `ns`, `mv` are exact. The script shifted
  `ts`, copied `mv`, `pi` and `sp` unchanged, and estimated `ns` from the base count.
- An `@PG` line is added, and `--window`/`--threshold` can be set.

## Performance

Apple M-series laptop (8 cores), dorado uBAM, default settings:

| Input | gc-splitter, 8 threads | gc-splitter, 1 thread | Python script |
|---|---|---|---|
| 13.7 MB, 10,479 reads | 0.35 s | | 10.6 s |
| 1.08 GB, 1,505,954 reads | 8.2 s (CRAM: 15.8 s) | 38.9 s | 883 s |

Peak memory on the 1 GB file is about 0.3 GB with one thread and 0.7 GB with
eight. Decompression, splitting and compression all run in parallel, and reads
that need no changes are copied without being decoded. The output is
byte-identical for any thread count.

## Testing

```sh
cargo test                                             # unit and end-to-end tests
scripts/check_with_samtools.sh target/release/gc-splitter   # htslib reads BAM/CRAM output
python scripts/reference.py in.bam out.bam             # independent pysam re-implementation
```

`scripts/reference.py` re-implements the rules above in plain Python and checks
an output file record by record (sequence, qualities, flags, every tag value
and the order of tags).

## License

MIT
