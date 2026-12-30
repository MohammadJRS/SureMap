#!/usr/bin/env python3
"""Decompose per-read divergence into substitutions vs indel bases, vectorized.
Validates totals against simlift.tsv divergence."""
import re
import numpy as np
from collections import defaultdict

cigre = re.compile(r"(\d+)([=XMIDN])")
blocks = defaultdict(list)
for path in ("hap1.paf", "hap2.paf"):
    for l in open(path):
        f = l.split("\t")
        if len(f) < 12: continue
        cg = next((t[5:] for t in f[12:] if t.startswith("cg:Z:")), None)
        if cg is None or not any(t == "tp:A:P" for t in f[12:]): continue
        blocks[f[0]].append((int(f[2]), int(f[3]), f[4], cg))
print("contigs with blocks:", len(blocks), flush=True)

valid = {}
oldiv = {}
for l in open("simlift.tsv"):
    f = l.rstrip().split("\t")
    if f[1] != ".":
        valid[f[0]] = True
        oldiv[f[0]] = int(f[4])
reads = defaultdict(list)
with open("sim.fq") as fh:
    while True:
        h = fh.readline()
        if not h: break
        seq = fh.readline(); fh.readline(); fh.readline()
        name = h[1:].split()[0]
        if name not in valid: continue
        _, c, p, s, e = name.split("|")
        p0 = int(p); reads[c].append((name, p0, p0 + len(seq.strip())))
print("reads grouped", flush=True)

out = open("divdecomp.tsv", "w")
ncheck = nmatch = 0
for c, lst in reads.items():
    if c not in blocks: continue
    hi = max(max(qe for qs, qe, st, cg in blocks[c]), max(p1 for _, _, p1 in lst)) + 2
    subpos = np.zeros(hi, dtype=np.int8)
    indpos = np.zeros(hi, dtype=np.int32)
    cover = np.zeros(hi, dtype=np.int8)
    for qs, qe, strand, cg in sorted(blocks[c]):
        cover[qs:qe] += 1
        step = 1 if strand == "+" else -1
        qp = qs if strand == "+" else qe
        for n, op in cigre.findall(cg):
            n = int(n)
            if op in "=XM":
                lo = qp if step == 1 else qp - n
                if op == "X":
                    subpos[max(0,lo):lo+n] += 1
                qp += step * n
            elif op == "I":
                lo = qp if step == 1 else qp - n
                indpos[max(0,lo):lo+n] += 1
                qp += step * n
            elif op in "DN":
                pos = qp if step == 1 else qp - 1
                if 0 <= pos < hi: indpos[pos] += n
    subcum = np.zeros(hi + 1, dtype=np.int32); np.cumsum(subpos, out=subcum[1:])
    indcum = np.zeros(hi + 1, dtype=np.int32); np.cumsum(indpos, out=indcum[1:])
    names, p0s, p1s = zip(*lst)
    p0a = np.array(p0s); p1a = np.array(p1s)
    okcover = (cover[np.minimum(p0a, hi-1)] == 1) & (cover[np.minimum(p1a-1, hi-1)] == 1)
    subs = subcum[p1a] - subcum[p0a]
    inds = indcum[p1a] - indcum[p0a]
    for i, nm in enumerate(names):
        if okcover[i]:
            out.write("%s\t%d\t%d\n" % (nm, subs[i], inds[i]))
            ncheck += 1
            if subs[i] + inds[i] == oldiv.get(nm, -1): nmatch += 1
out.close()
print("wrote divdecomp.tsv; total-match validation: %d of %d agree with simlift div" % (nmatch, ncheck))
