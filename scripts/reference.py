#!/usr/bin/env python3
"""Independent, slow reference implementation of gc-splitter's rules (pysam).

Compares gc-splitter output with what these rules predict, record by record:
sequence, qualities, flags, tag order and every tag value.

    python scripts/reference.py input.bam gc-splitter-output.bam [--window 8 --threshold 0.9 --min-length 50]
"""
import argparse
import math
import struct
import sys

import pysam


def f32(x):
    return struct.unpack("f", struct.pack("f", x))[0]


def gc_regions(seq, w, t):
    regions = []
    for i in range(len(seq) - w + 1):
        win = seq[i:i + w]
        if sum(b in "GC" for b in win) / w >= t:
            if regions and i <= regions[-1][1]:
                regions[-1][1] = i + w
            else:
                regions.append([i, i + w])
    return regions


def expected(read, w, t, min_len):
    seq = read.query_sequence or ""
    n = len(seq)
    regions = gc_regions(seq, w, t)
    if not regions:
        return [(read.query_name, seq, read.query_qualities, read.get_tags(with_value_type=True))] if n >= min_len else []
    tags = read.get_tags(with_value_type=True)
    d = {k: v for k, v, _ in tags}
    qual = read.query_qualities
    ns, ts = d.get("ns"), d.get("ts", 0)
    signal = ns is not None and ns >= ts >= 0
    moves = None
    if signal and "mv" in d:
        mv = list(d["mv"])
        stride, mvs = mv[0], mv[1:]
        idx = [i for i, m in enumerate(mvs) if m == 1]
        if stride > 0 and mvs and mvs[0] == 1 and len(idx) == n:
            moves = (stride, mvs, idx)
    pi = d.get("pi", read.query_name)
    sp0 = d.get("sp", 0)
    out = []
    bounds = [0] + [x for r in regions for x in r] + [n]
    k = 0
    for s, e in zip(bounds[::2], bounds[1::2]):
        if e - s < min_len or e == s:
            continue
        k += 1
        if signal:
            if moves:
                a = moves[0] * moves[2][s]
                b = moves[0] * moves[2][e] if e < n else None
            else:
                per = (ns - ts) / n
                a = int(s * per)
                b = int(e * per) if e < n else None
            off = ts + a
            stop = ns if b is None else ts + b
            seg_ns = max(stop - off, 0)
        new = []
        for tag, val, ty in tags:
            if tag == "qs" and qual is not None:
                q = qual[s:e]
                new.append((tag, f32(-10 * math.log10(sum(10 ** (-x / 10) for x in q) / len(q))), "f"))
            elif tag == "ns":
                new.append((tag, seg_ns, "i") if signal else (tag, val, ty))
            elif tag == "ts":
                if signal:
                    new.append((tag, 0, "i"))
            elif tag == "du":
                if signal and ns > 0:
                    new.append((tag, f32(val * seg_ns / ns), "f"))
                else:
                    new.append((tag, f32(val * (e - s) / n), "f"))
            elif tag == "pi":
                new.append((tag, pi, "Z"))
            elif tag == "sp":
                if signal:
                    new.append((tag, sp0 + off, "i"))
            elif tag == "mv":
                if moves:
                    stride, mvs, idx = moves
                    a_i = idx[s]
                    b_i = idx[e] if e < n else len(mvs)
                    new.append((tag, [stride] + mvs[a_i:b_i], ty))
            elif tag in ("MM", "ML", "MN", "Mm", "Ml"):
                raise SystemExit("reference does not model MM/ML; use the unit tests")
            else:
                new.append((tag, val, ty))
        if "pi" not in d:
            new.append(("pi", pi, "Z"))
        if "sp" not in d and signal:
            new.append(("sp", sp0 + off, "i"))
        out.append((f"{read.query_name}_part{k}", seq[s:e], qual[s:e] if qual is not None else None, new))
    return out


def norm(tags):
    res = []
    for tag, val, ty in tags:
        if ty in "cCsSiI":
            ty = "i"
        if ty == "f":
            val = f32(val)
        if hasattr(val, "tolist"):
            val = val.tolist()
        if isinstance(val, (list, tuple)):
            val = list(val)
        res.append((tag, val, ty))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input")
    ap.add_argument("output")
    ap.add_argument("--window", type=int, default=8)
    ap.add_argument("--threshold", type=float, default=0.9)
    ap.add_argument("--min-length", type=int, default=50)
    a = ap.parse_args()
    inp = pysam.AlignmentFile(a.input, check_sq=False)
    outp = pysam.AlignmentFile(a.output, check_sq=False)
    out_iter = iter(outp)
    n_reads = n_recs = 0
    for read in inp:
        n_reads += 1
        for name, seq, qual, tags in expected(read, a.window, a.threshold, a.min_length):
            n_recs += 1
            got = next(out_iter, None)
            ctx = f"record {n_recs} ({name})"
            if got is None:
                sys.exit(f"MISSING {ctx}")
            if got.query_name != name:
                sys.exit(f"NAME {ctx}: got {got.query_name}")
            if (got.query_sequence or "") != seq:
                sys.exit(f"SEQ {ctx}")
            gq = got.query_qualities
            if (None if gq is None else list(gq)) != (None if qual is None else list(qual)):
                sys.exit(f"QUAL {ctx}")
            if got.flag != read.flag or got.mapping_quality != read.mapping_quality:
                sys.exit(f"FLAG/MAPQ {ctx}")
            g, e = norm(got.get_tags(with_value_type=True)), norm(tags)
            if g != e:
                for x, y in zip(g, e):
                    if x != y:
                        print("got     ", str(x)[:120], "\nexpected", str(y)[:120])
                if len(g) != len(e):
                    print("tag count", len(g), len(e))
                sys.exit(f"TAGS {ctx}")
    if next(out_iter, None) is not None:
        sys.exit("EXTRA records in output")
    print(f"OK: {n_reads} input reads, {n_recs} output records match the reference")


if __name__ == "__main__":
    main()
