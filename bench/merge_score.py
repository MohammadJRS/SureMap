#!/usr/bin/env python3
"""merge per-part scanner outputs into accuracy-by-divergence table.
merge_score.py out.tsv truth.bin label=out1.bin,out2.bin,... [label=... ...]"""
import sys, numpy as np

outp = sys.argv[1]
tb = open(sys.argv[2], "rb").read(16)
import struct
magic, nreads, nchroms, _ = struct.unpack("<IIII", tb)
off = 16 + nchroms * 32
t = np.memmap(sys.argv[2], dtype=np.dtype([("chrom","<u4"),("t0","<u4"),("t1","<u4"),("div","<u2"),("flags","<u2")]), mode="r", offset=off, shape=(nreads,))
valid = (t["flags"] & 1).astype(bool)
divv = np.minimum(t["div"], 15)
print(nreads, "reads,", valid.sum(), "with home", flush=True)

orec = np.dtype([("mapped","u1"),("correct","u1"),("nm","<u2"),("pad","<u4")])
rows = {}
for arg in sys.argv[3:]:
    label, paths = arg.split("=")
    parts = [np.memmap(p, dtype=orec, mode="r", shape=(nreads,)) for p in paths.split(",")]
    mapped = np.zeros(nreads, dtype=bool)
    correct = np.zeros(nreads, dtype=bool)
    bestnm = np.full(nreads, 0xFFFF, dtype=np.uint32)
    chosenok = np.zeros(nreads, dtype=bool)
    for pt in parts:
        m = pt["mapped"].astype(bool)
        nm = pt["nm"].astype(np.uint32)
        better = m & (nm < bestnm)
        chosenok[better] = pt["correct"].astype(bool)[better]
        bestnm[better] = nm[better]
        mapped |= m
    sel = valid
    cor = sel & mapped & chosenok
    wrg = sel & mapped & ~chosenok
    unm = sel & ~mapped
    stat = np.zeros((16, 3), dtype=np.int64)
    for cls, arr in (("c", cor), ("w", wrg), ("u", unm)):
        cnt = np.bincount(divv[arr], minlength=16)[:16]
        stat[:, {"c":0,"w":1,"u":2}[cls]] = cnt
    rows[label] = stat
    n = stat.sum()
    print("%s: correct %d (%.1f%%)  wrong-locus %d (%.1f%%)  unmapped %d (%.1f%%)  [n=%d]" % (
        label, stat[:,0].sum(), 100.0*stat[:,0].sum()/max(1,n), stat[:,1].sum(), 100.0*stat[:,1].sum()/max(1,n), stat[:,2].sum(), 100.0*stat[:,2].sum()/max(1,n), n), flush=True)

with open(outp, "w") as o:
    labels = sorted(rows)
    print("\t".join(["div"] + [l+"_"+s for l in labels for s in ("correct","wrong","unmapped")]), file=o)
    for b in range(16):
        print("\t".join([str(b)] + [str(x) for l in labels for x in rows[l][b]]), file=o)
print("wrote", outp)
