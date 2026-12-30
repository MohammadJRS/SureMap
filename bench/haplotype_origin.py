#!/usr/bin/env python3
"""Where do the called haplotypes come from? For each cluster, take every 31-mer covering a
called substitution and look for it (a) within 5 kb in the reference, (b) anywhere in the
reference, (c) anywhere in a second assembly.
Usage: haplotype_origin.py support.tsv validated.tsv ref.fa other.fa[.gz]"""
import sys, gzip
from collections import defaultdict
import numpy as np, pysam
K, NEAR = 31, 5000
support, validated, ref, other = sys.argv[1:5]
label, calls = {}, defaultdict(list)
for l in open(support):
    f = l.split(); label[f[0]] = f[4]
for l in open(validated):
    f = l.split()
    if f[0] in label: calls[f[0]].append((f[1], int(f[2]) - 1, f[3], f[4]))
code = np.full(256, 4, np.uint8)
for i, b in enumerate(b"ACGT"): code[b] = i; code[b + 32] = i

def kmers(a):
    """2-bit value of each K-mer; windows holding an unknown base are flagged False"""
    n = len(a) - K + 1
    x = (a & 3).astype(np.uint64)
    parts, have = {1: x}, 1
    while have * 2 <= K:
        p = parts[have]; parts[have * 2] = (p[:-have] << np.uint64(2 * have)) | p[have:]; have *= 2
    v, done = None, 0
    for w in sorted(parts, reverse=True):
        if K - done >= w:
            p = parts[w][done:done + n]
            v = p.copy() if v is None else (v << np.uint64(2 * w)) | p
            done += w
    bad = np.concatenate(([0], np.cumsum(a > 3)))
    return v, bad[K:] == bad[:-K]

def encode(s): return code[np.frombuffer(s.encode(), np.uint8)]
def rc(a): return np.where(a > 3, a, 3 - a)[::-1]

fa, info, query = pysam.FastaFile(ref), {}, []
for c, v in calls.items():
    ch = v[0][0]; s = max(0, v[0][1] - NEAR)
    seq = fa.fetch(ch, s, v[-1][1] + NEAR).upper(); alt = list(seq)
    for _, p, r, a in v:
        assert seq[p - s] == r; alt[p - s] = a
    alt = "".join(alt)
    ks = [sorted({alt[i:i + K] for i in range(p - s - K + 1, p - s + 1)}) for _, p, _, _ in v]
    info[c] = [ks, [any(k in seq for k in q) for q in ks]]
    query += [k for q in ks for k in q]
query = sorted(set(query))
fwd = np.array([kmers(encode(k))[0][0] for k in query]); rev = np.array([kmers(rc(encode(k)))[0][0] for k in query])
targets = np.unique(np.concatenate((fwd, rev)))
prefilter = np.zeros(1 << 24, bool); prefilter[targets & np.uint64((1 << 24) - 1)] = True

def scan(path):
    found = set()
    def do(seq):
        a = code[np.frombuffer(seq, np.uint8)]
        for i in range(0, len(a) - K + 1, 1 << 24):
            v, ok = kmers(a[i:i + (1 << 24) + K - 1])
            v = v[ok & prefilter[v & np.uint64((1 << 24) - 1)]]
            found.update(v[np.isin(v, targets)].tolist())
    buf = []
    for l in (gzip.open if path.endswith("gz") else open)(path, "rb"):
        if l[:1] == b">":
            if buf: do(b"".join(buf))
            buf = []
        else: buf.append(l.rstrip())
    do(b"".join(buf))
    return {k for k, f, r in zip(query, fwd.tolist(), rev.tolist()) if f in found or r in found}

refk, othk = scan(ref), scan(other)
print("cluster", "label", "chrom", "start", "end", "n_sub", "near_in_ref", "anywhere_in_ref", "in_other", sep="\t")
for c, (ks, near) in info.items():
    v = calls[c]
    print(c, label[c], v[0][0], v[0][1] + 1, v[-1][1] + 1, len(v), sum(near),
          sum(any(k in refk for k in q) for q in ks), sum(any(k in othk for k in q) for q in ks), sep="\t")
