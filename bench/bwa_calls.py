#!/usr/bin/env python3
"""The caller of cluster_calls.py on primary alignments of another mapper: bwa_calls.py out.tsv ref.fa in.sam min_mapq"""
import re, sys
from collections import defaultdict
import pysam
out, ref, sam, minq = sys.argv[1], pysam.FastaFile(sys.argv[2]), sys.argv[3], int(sys.argv[4])
seen, by, n = set(), defaultdict(list), 0
for l in open(sam):
    if l[0] == "@": continue
    f = l.split("\t", 10); flag = int(f[1])
    if flag & 0x904 or int(f[4]) < minq: continue
    n += 1; key = (f[2], int(f[3]) - 1, flag & 16, f[9])
    if key in seen: continue
    seen.add(key); by[f[2]].append((key[1], key[2], f[5], f[9]))
calls = clusters = 0
with open(out, "w") as o:
    for c in sorted(by):
        g = ref.fetch(c).upper(); alt, cov = defaultdict(list), defaultdict(int)
        for p, s, cig, q in by[c]:
            a, i = p, 0
            for k, op in re.findall(r"(\d+)([MIDS])", cig):
                k = int(k)
                if op == "M":
                    for j in range(k):
                        cov[a + j] += 1
                        if q[i + j] != g[a + j] and q[i + j] != "N": alt[(a + j, q[i + j])].append((p, s))
                    a += k; i += k
                elif op == "D": a += k
                else: i += k
        last = -10**9
        for pos, b in sorted(k for k, v in alt.items() if len(v) >= 8 and len({x[0] for x in v}) >= 3 and len(v) >= 0.8 * cov[k[0]]):
            clusters += pos - last > 100; last = pos; calls += 1
            print(clusters, c, pos + 1, g[pos], b, len(alt[(pos, b)]), cov[pos], sep="\t", file=o)
print("%s MAPQ>=%d: %d reads, %d after duplicates, %d calls in %d clusters" % (sam, minq, n, len(seen), calls, clusters))
