#!/usr/bin/env python3
"""simlift.tsv -> truth.bin  (binary, mmap-able, shared across scanners)
layout: magic u32, nreads u32, nchroms u32, pad u32; then nchroms x 32B names;
then nreads x 16B records {chrom u32, t0 u32, t1 u32, div u16, flags u16}"""
import sys, struct, re

chroms = {}
recs = {}
maxid = -1
for l in open("simlift.tsv"):
    f = l.rstrip("\n").split("\t")
    m = re.match(r"r(\d+)\|", f[0])
    if not m: continue
    i = int(m.group(1))
    maxid = max(maxid, i)
    if f[1] == ".":
        recs[i] = None; continue
    c = chroms.setdefault(f[1], len(chroms))
    recs[i] = (c, int(f[2]), int(f[3]), int(f[4]))
n = maxid + 1
with open("truth.bin", "wb") as o:
    o.write(struct.pack("<IIII", 0x53545254, n, len(chroms), 0))
    inv = sorted(chroms, key=chroms.get)
    for name in inv:
        o.write(name.encode().ljust(32, b"\0"))
    z = struct.pack("<IIIHH", 0, 0, 0, 0, 0)
    w = 0
    for i in range(n):
        r = recs.get(i)
        if r is None: o.write(z)
        else:
            o.write(struct.pack("<IIIHH", r[0], r[1], r[2], min(r[3], 65535), 1)); w += 1
print("truth.bin:", n, "reads,", w, "with home,", len(chroms), "chroms")
