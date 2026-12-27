#!/usr/bin/env python3
"""Pile up SNVs from SAM and score against planted truth.

score_clusters.py ref.fa prefix label sam [sam ...]
The same naive caller is used for every tool: primary/supplementary records with
MAPQ >= 10, depth >= 8, alternate fraction >= 0.5. Several SAMs are pooled; a
read already placed (MAPQ >= 10) by an earlier SAM is ignored in later ones.
With the label ending in "+clipped", the first SAM's reads with >= 10 clipped bases
are handed to the later SAMs, and dropped from the first if placed there.
"""
import re, sys
from collections import defaultdict
ref, prefix, label, sams = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
g = "".join(l.strip().upper() for l in open(ref) if l[0] != ">")
truth = {}
for l in open(prefix + ".truth.tsv"):
    p, r, a, c, n = l.split(); truth[(int(p) - 1, a)] = int(n) if c != "-1" else -1
depth, alt = [0] * len(g), defaultdict(int)
used, wrong, placed = set(), 0, 0
handover = set()
if label.endswith("+clipped"):
    clipped = set()
    for l in open(sams[0]):
        if l[0] == "@": continue
        f = l.split("\t", 6); flag = int(f[1])
        if not flag & 0x904 and sum(int(n) for n in re.findall(r"(\d+)[SH]", f[5])) >= 10:
            clipped.add(f[0] + ("/2" if flag & 128 else "/1"))
    for sam in sams[1:]:
        for l in open(sam):
            if l[0] == "@": continue
            f = l.split("\t", 5)
            key = f[0] + ("/2" if sam.endswith("_2.sam") else "/1")
            if int(f[4]) >= 10 and key in clipped: handover.add(key)
for sam in sams:
    new = set()
    for l in open(sam):
        if l[0] == "@": continue
        f = l.split("\t", 11); flag = int(f[1])
        if flag & 0x104 or int(f[4]) < 10: continue
        mate = "2" if flag & 128 else "1"
        if sam.endswith("_2.sam"): mate = "2"
        key = f[0] + "/" + mate
        if key in used or (sam == sams[0] and key in handover): continue
        new.add(key)
        p, q, s = int(f[3]) - 1, 0, f[9]
        if not flag & 0x800:
            placed += 1
            wrong += abs(p - int(f[0].split("|")[int(mate)])) > 300
        for n, o in re.findall(r"(\d+)([MIDNSHP=X])", f[5]):
            n = int(n)
            if o in "M=X":
                for i in range(n):
                    depth[p + i] += 1
                    if s[q + i] != g[p + i]: alt[(p + i, s[q + i])] += 1
                p += n; q += n
            elif o in "IS": q += n
            elif o in "DN": p += n
    used |= new
calls = {k for k, v in alt.items() if depth[k[0]] >= 8 and v >= 0.5 * depth[k[0]] and g[k[0]] != "N"}
tot, hit = defaultdict(int), defaultdict(int)
for k, n in truth.items():
    tot[n] += 1; hit[n] += k in calls
fp = len([k for k in calls if k not in truth])
print("%-28s" % label, " ".join("%s:%.1f" % ("bg" if n < 0 else n, 100.0 * hit[n] / tot[n]) for n in sorted(tot)),
      "| false calls %d | reads placed %d, >300bp off %d" % (fp, placed, wrong))
