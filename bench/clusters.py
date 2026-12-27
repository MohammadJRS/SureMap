#!/usr/bin/env python3
"""Plant clustered variants in a contig and simulate paired reads from the result.

clusters.py ref.fa outprefix coverage read_len seed

Background: one SNV per 1000 bp. Clusters: every 10 kb of ACGT-only sequence a
100 bp window receives n SNVs (n cycles over 0,2,4,6,8,10,12,15; 10% of the
events are 1 bp indels). The donor is homozygous. Reads: Illumina-like FR
pairs, insert 400+-50, 0.3% substitutions. Writes truth.tsv (pos, ref, alt,
cluster id, n), and read names carry the reference position of their first base.
"""
import random, sys
ref, out, cov, L, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
rng = random.Random(seed)
g = "".join(l.strip().upper() for l in open(ref) if l[0] != ">")
name = open(ref).readline()[1:].split()[0]
sizes = [0, 2, 4, 6, 8, 10, 12, 15]
ev, truth, cid = {}, [], 0
other = lambda c: rng.choice([b for b in "ACGT" if b != c])
for start in range(0, len(g) - 10000, 10000):
    if "N" in g[start:start + 10000]: continue
    n = sizes[cid % len(sizes)]
    for p in rng.sample(range(start + 5000, start + 5100), n):
        kind = "S" if rng.random() < 0.9 else rng.choice("ID")
        ev[p] = (kind, other(g[p]) if kind == "S" else rng.choice("ACGT"), cid, n)
    for p in rng.sample(range(start, start + 10000), 10):
        if not (start + 4700 <= p < start + 5400): ev[p] = ("S", other(g[p]), -1, 0)
    cid += 1
seq, pos, last = [], [], 0
for p in sorted(ev):
    seq.append(g[last:p]); pos.extend(range(last, p))
    k, b, c, n = ev[p]
    if k == "S": seq.append(b); pos.append(p); truth.append((p + 1, g[p], b, c, n))
    elif k == "I": seq.append(g[p] + b); pos += [p, p]
    last = p + 1
seq.append(g[last:]); pos.extend(range(last, len(g)))
donor = "".join(seq)
with open(out + ".truth.tsv", "w") as f:
    for t in truth: f.write("\t".join(map(str, t)) + "\n")
comp = str.maketrans("ACGT", "TGCA")
def noisy(s): return "".join(other(c) if rng.random() < 0.003 else c for c in s)
pairs = int(cov * sum(c != "N" for c in g) / (2 * L)); i = 0
with open(out + "_1.fq", "w") as a, open(out + "_2.fq", "w") as b:
    while i < pairs:
        ins = max(L, int(rng.gauss(400, 50))); p = rng.randrange(len(donor) - ins)
        frag = donor[p:p + ins]
        if "N" in frag: continue
        x, y = (noisy(frag[:L]), pos[p]), (noisy(frag[-L:].translate(comp)[::-1]), pos[p + ins - L])
        if rng.random() < 0.5: x, y = y, x
        nm = "p%d|%d|%d" % (i, x[1], y[1])
        a.write("@%s/1\n%s\n+\n%s\n" % (nm, x[0], "I" * L)); b.write("@%s/2\n%s\n+\n%s\n" % (nm, y[0], "I" * L)); i += 1
print("clusters", cid, "variants", len(truth), "pairs", pairs)
