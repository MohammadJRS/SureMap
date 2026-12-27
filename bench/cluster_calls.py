#!/usr/bin/env python3
"""Merge per-part SureMap 2 output of difficult reads and call variants from it.

cluster_calls.py out.tsv part1.sam part2.sam ...   (each made with -x 2 -k 3)
A read is used if no other location, in any part, is within 2 edits of its best.
Reads with the same strand, position and sequence count once. A substitution is called with
>= 8 supporting reads, >= 3 distinct start positions and >= 80% of the difficult reads there.
"""
import re, sys
from collections import defaultdict
best = {}
for path in sys.argv[2:]:
    mate = None
    for l in open(path):
        if l[0] == "@": continue
        f = l.rstrip("\n").split("\t"); flag = int(f[1])
        if flag & 4: continue
        nm = int(f[11][5:]); rec = (nm, f[2], int(f[3]), flag & 16, f[5], f[9] if f[9] != "*" else None)
        best.setdefault(f[0], []).append(rec)
print("difficult reads with a location:", len(best))
seen, piles, unique = set(), defaultdict(lambda: defaultdict(list)), 0
cov = defaultdict(int)
for name, r in best.items():
    r.sort(key=lambda x: x[0])
    if len(r) > 1 and r[1][0] <= r[0][0] + 2: continue
    unique += 1
    nm, c, p, s, cig, seq = r[0]
    if (c, p, s, seq) in seen: continue
    seen.add((c, p, s, seq))
print("uniquely placed (margin > 2 edits):", unique, " after removing duplicates:", len(seen))
import pysam
ref = pysam.FastaFile(sys.argv[1] + ".ref")
for c, p, s, seq in seen: pass
by = defaultdict(list)
for name, r in best.items():
    if len(r) > 1 and r[1][0] <= r[0][0] + 2: continue
    nm, c, p, s, cig, seq = r[0]
    if (c, p, s, seq) in seen: seen.discard((c, p, s, seq)); by[c].append((p - 1, s, cig, seq))
out = open(sys.argv[1], "w"); calls = clusters = 0
for c in sorted(by):
    g = ref.fetch(c).upper(); alt = defaultdict(list); cov = defaultdict(int)
    for p, s, cig, q in by[c]:
        a = p; i = 0
        for n, o in re.findall(r"(\d+)([MID])", cig):
            n = int(n)
            if o == "M":
                for j in range(n):
                    cov[a + j] += 1
                    if q[i + j] != g[a + j] and q[i + j] != "N": alt[(a + j, q[i + j])].append((p, s))
                a += n; i += n
            elif o == "I": i += n
            else: a += n
    good = sorted(k for k, v in alt.items() if len(v) >= 8 and len({x[0] for x in v}) >= 3 and len(v) >= 0.8 * cov[k[0]])
    last = -10**9
    for pos, a in good:
        if pos - last > 100: clusters += 1
        last = pos; calls += 1
        out.write("%d\t%s\t%d\t%s\t%s\t%d\t%d\n" % (clusters, c, pos + 1, g[pos], a, len(alt[(pos, a)]), cov[pos]))
print("substitution calls:", calls, "in clusters:", clusters)
