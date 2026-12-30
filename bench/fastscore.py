#!/usr/bin/env python3
"""Score mapper placement using the cached lift (simlift.tsv). Same logic as simscore.py.
fastscore.py score-out.tsv simlift.tsv name=reads.sam [name=reads.sam ...]"""
import sys, re
from collections import defaultdict

outp, liftp = sys.argv[1], sys.argv[2]
cigre = re.compile(r"(\d+)([MIDNSHP=X])")
info = {}
nohome = 0
for l in open(liftp):
    f = l.rstrip().split("\t")
    if f[1] == ".":
        nohome += 1; continue
    info[f[0]] = (f[1], int(f[2]), int(f[3]), int(f[4]))
print(len(info), "reads with home,", nohome, "excluded", flush=True)

rows = {}
for arg in sys.argv[3:]:
    label, sam = arg.split("=")
    stat = defaultdict(lambda: [0, 0, 0])
    for l in open(sam):
        if l[0] == "@": continue
        f = l.split("\t", 5)
        if int(f[1]) & 0x900: continue
        name = f[0]
        if name not in info: continue
        tn, t0, t1, dv = info[name]
        b = min(dv, 15)
        if int(f[1]) & 4:
            stat[b][2] += 1; continue
        cg = f[5].split("\t")[0] if len(f) > 5 else ""
        alen = sum(int(n) for n, op in cigre.findall(cg) if op in "MDN=X")
        pos = int(f[3]) - 1
        ov = max(0, min(t1, pos + alen) - max(t0, pos))
        ok = f[2] == tn and ov >= 0.5 * (t1 - t0 + 1)
        stat[b][0] += ok
        stat[b][1] += not ok
    rows[label] = stat
    tot = [sum(x[i] for x in stat.values()) for i in range(3)]
    n = sum(tot)
    print("%s: correct %d (%.1f%%)  wrong-locus %d (%.1f%%)  unmapped %d (%.1f%%)" % (
        label, tot[0], 100.0*tot[0]/max(1,n), tot[1], 100.0*tot[1]/max(1,n), tot[2], 100.0*tot[2]/max(1,n)), flush=True)

with open(outp, "w") as o:
    hdr = ["div"]
    for label in sorted(rows): hdr += [label+"_correct", label+"_wrong", label+"_unmapped"]
    print("\t".join(hdr), file=o)
    for b in range(16):
        line = [str(b)]
        for label in sorted(rows): line += [str(x) for x in rows[label].get(b, [0, 0, 0])]
        print("\t".join(line), file=o)
print("wrote", outp)
