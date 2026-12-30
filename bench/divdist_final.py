#!/usr/bin/env python3
"""Final divergence distribution over both haplotypes for the paper.
Counts edits per 76bp window of donor sequence along primary assembly-GRCh38 alignments."""
import re, sys
import numpy as np
cigre = re.compile(r"(\d+)([MIDNSHP=X])")
tot = np.zeros(16, dtype=np.int64); covered = 0
for path in sys.argv[1:]:
    for l in open(path):
        f = l.split("\t")
        if len(f) < 12: continue
        cg = next((t[5:] for t in f[12:] if t.startswith("cg:Z:")), None)
        if cg is None or not any(t == "tp:A:P" for t in f[12:]): continue
        qs, qe, strand = int(f[2]), int(f[3]), f[4]
        length = qe - qs
        if length < 76: continue
        ed = np.zeros(length + 76, dtype=np.int32)
        qp = qs if strand == "+" else qe
        step = 1 if strand == "+" else -1
        for n, op in cigre.findall(cg):
            n = int(n)
            if op in "=XM":
                if op == "X":
                    idx = qp + step*np.arange(n) - qs
                    idx = idx[(idx >= 0) & (idx < length)]
                    ed[idx] += 1
                qp += step*n
            elif op == "I":
                idx = qp + step*np.arange(n) - qs
                idx = idx[(idx >= 0) & (idx < length)]
                ed[idx] += 1
                qp += step*n
            elif op in "DN":
                pos = qp - qs
                if 0 <= pos < length: ed[pos] += n
        c = np.cumsum(ed[:length])
        # sampled every 25 bp for the final estimate
        idxs = range(0, length - 76, 25)
        win = np.empty(len(idxs), dtype=np.int32)
        for j, i in enumerate(idxs):
            win[j] = c[i+75] - (c[i-1] if i else 0)
        covered += length
        bc = np.clip(win, 0, 15)
        for b in range(16): tot[b] += np.count_nonzero(bc == b) * 25
print("aligned donor sequence sampled: %.0f Mb" % (covered/1e6))
totbp = tot.sum()
for b in range(16):
    print("%d\t%.3f" % (b, 100.0*tot[b]/totbp))
print("KEY NUMBERS:")
print("zero-edit windows: %.1f%%" % (100.0*tot[0]/totbp))
print("at most one edit: %.1f%%" % (100.0*(tot[0]+tot[1])/totbp))
print("8+ edits: %.2f%%" % (100.0*tot[8:].sum()/totbp))
