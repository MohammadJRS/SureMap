#!/usr/bin/env python3
"""Compare two all-best SAM files: compare_sam.py a.sam b.sam [tolerance]

Reports, per read, whether the best NM agrees and whether each tool's set of
best locations (chrom, strand, position +- tolerance) is covered by the other.
"""
import sys
from collections import Counter

tol = int(sys.argv[3]) if len(sys.argv) > 3 else 10


def load(path):
    reads = {}
    for line in open(path):
        if line[0] == "@":
            continue
        f = line.rstrip("\n").split("\t")
        flag = int(f[1])
        r = reads.setdefault(f[0], [None, []])
        if flag & 4:
            continue
        nm = next(int(t[5:]) for t in f[11:] if t.startswith("NM:i:"))
        if r[0] is None or nm < r[0]:
            r[0], r[1] = nm, []
        if nm == r[0]:
            r[1].append((f[2], flag & 16, int(f[3])))
    return reads


def covered(x, y):
    return all(any(c == c2 and s == s2 and abs(p - p2) <= tol for c2, s2, p2 in y) for c, s, p in x)


a, b = load(sys.argv[1]), load(sys.argv[2])
n, ex = Counter(), {}
for name in a:
    na, la = a[name]
    nb, lb = b.get(name, (None, []))
    if na != nb:
        k = "A better" if nb is None or (na is not None and na < nb) else "B better"
    elif na is None:
        k = "both unmapped"
    elif len(la) > 2000 or len(lb) > 2000:
        k = "same distance (sets too large to compare)"
    else:
        ca, cb = covered(la, lb), covered(lb, la)
        k = "identical" if ca and cb else "A has extra locations" if cb else "B has extra locations" if ca else "both differ"
    n[k] += 1
    ex.setdefault(k, []).append((name, na, la[:3], nb, lb[:3]))
for k, v in n.most_common():
    print("%-45s %d" % (k, v))
for k in ("A better", "B better", "A has extra locations", "B has extra locations", "both differ"):
    for e in ex.get(k, [])[:3]:
        print("  ", k, e)
