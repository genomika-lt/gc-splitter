#!/usr/bin/env python3
"""Write tests/data/edge.sam: hand-made reads covering edge cases.

    python scripts/make_edge_fixture.py > tests/data/edge.sam
    samtools view -b -o tests/data/edge.bam tests/data/edge.sam
"""
import random

random.seed(7)
RG = "rg1"


def at_rich(n):
    # A/T-rich filler with isolated C/G so no 8-bp G/C run appears by chance.
    return "".join(random.choice("AATTAC" if i % 3 else "AATT") for i in range(n))


def qual(n, base=20):
    return "".join(chr(33 + base + (i * 7) % 15) for i in range(n))


def moves(n, stride=2):
    # one base every 1-3 move steps
    mv = []
    for i in range(n):
        mv += [1] + [0] * (i % 3)
    return [stride] + mv


def mm_tags(seq):
    cs = [i for i, b in enumerate(seq) if b == "C"]
    calls = cs[::2]  # every other C
    skips, prev = [], 0
    for c in calls:
        r = cs.index(c)
        skips.append(r - prev)
        prev = r + 1
    mm = "C+m?" + "".join(f",{s}" for s in skips) + ";"
    ml = [(17 * i) % 256 for i in range(len(calls))]
    return f"MM:Z:{mm}", "ML:B:C," + ",".join(map(str, ml)), f"MN:i:{len(seq)}"


def line(name, seq, q, tags):
    return "\t".join([name, "4", "*", "0", "0", "*", "*", "0", "0", seq, q] + tags)


out = ["@HD\tVN:1.6\tSO:unknown", f"@RG\tID:{RG}\tPL:ONT", "@PG\tID:basecaller\tPN:dorado\tVN:1.3.2"]
GC = "GGGGCCCC"

# 1. no GC-rich window: written unchanged
s = at_rich(70)
out.append(line("plain", s, qual(70), ["qs:f:20.5", "du:f:0.25", f"RG:Z:{RG}"]))

# 2. one linker, move table, signal tags, modified bases
s = at_rich(61) + GC + "GC" + at_rich(55)
mv = moves(len(s))
ns = 5 + mv[0] * (len(mv) - 1) + 1
out.append(line("linker_mv", s, qual(len(s)), [
    "qs:f:15", f"du:f:{ns / 5000:.4f}", f"ns:i:{ns}", "ts:i:5",
    "mv:B:c," + ",".join(map(str, mv)), *mm_tags(s), f"RG:Z:{RG}"]))

# 3. GC runs at both ends and two linkers in the middle (odd offsets)
s = "CCCCGGGGC" + at_rich(51) + GC + at_rich(53) + "A" + GC + "C" + at_rich(57) + "GGGCCCCGG"
out.append(line("ends_and_two_linkers", s, qual(len(s), 10), [
    "qs:f:12", "du:f:1", f"ns:i:{len(s) * 9 + 3}", "ts:i:3", f"RG:Z:{RG}"]))

# 4. already split by dorado (pi/sp present), signal without move table
s = at_rich(64) + GC + at_rich(66)
out.append(line("child_of_dorado", s, qual(len(s)), [
    "qs:f:18", "du:f:0.5", "ns:i:1400", "ts:i:12", "pi:Z:parent-uuid", "sp:i:5000", f"RG:Z:{RG}"]))

# 5. no qualities and no signal tags
s = at_rich(52) + GC + at_rich(60)
out.append(line("no_qual", s, "*", ["qs:f:9.5", "du:f:0.3", f"RG:Z:{RG}"]))

# 6. one piece too short (discarded), other kept
s = at_rich(20) + GC + at_rich(80)
out.append(line("one_short_piece", s, qual(len(s)), ["qs:f:11", f"RG:Z:{RG}"]))

# 7. read entirely made of G/C
out.append(line("all_gc", "GCGCGCGCGCGCGCGCGCGC" * 4, qual(80), ["qs:f:25"]))

# 8. shorter than the window, and 9. empty sequence
out.append(line("tiny", "GCG", qual(3), ["qs:f:20"]))
out.append(line("empty", "*", "*", ["qs:f:0"]))

# 10. 7 of 8 G/C: not GC-rich with the default threshold
s = at_rich(60) + "GGGGACCC" + at_rich(60)
out.append(line("seven_of_eight", s, qual(len(s)), ["qs:f:16"]))

print("\n".join(out))
