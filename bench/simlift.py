#!/usr/bin/env python3
"""Vectorized truth-lifting for the simulation benchmark: precompute per-read lifted span and divergence.
simlift.py out.tsv sim.fq hap1.paf hap2.paf — writes: readname, target, t0, t1, divergence per read (or blank if no home)."""
import sys, gzip, re
import numpy as np
from collections import defaultdict

outp, fq = sys.argv[1], sys.argv[2]
cigre = re.compile(r"(\d+)([MIDNSHP=X])")

# parse pafs into per-contig block lists
blocks = defaultdict(list)
for path in sys.argv[3:]:
    for l in open(path):
        f = l.split("\t")
        if len(f) < 12: continue
        cg = next((t[5:] for t in f[12:] if t.startswith("cg:Z:")), None)
        if cg is None or not any(t == "tp:A:P" for t in f[12:]): continue
        blocks[f[0]].append((int(f[2]), int(f[3]), f[4], f[5], int(f[7]), cg))

# expand each block into arrays: query positions (alignment-oriented) -> target positions, edit flags
conv = {}
for qn, bl in blocks.items():
    arr = []
    for qs, qe, strand, tn, ts, cg in sorted(bl):
        qp, tp = (qs, ts) if strand == "+" else (qe, ts)
        step = 1 if strand == "+" else -1
        qpts, tpts = [qp], [tp]
        edpos, edcnt = [], []
        for n, op in cigre.findall(cg):
            n = int(n)
            if op in "=XM":
                if op == "X":
                    idx = qp + step*np.arange(n)
                    edpos.append(idx); edcnt.append(np.ones(n, dtype=np.int32))
                qp += step*n; tp += n
            elif op == "I":
                idx = qp + step*np.arange(n)
                edpos.append(idx); edcnt.append(np.ones(n, dtype=np.int32))
                qp += step*n
            elif op in "DN":
                edpos.append(np.array([qp])); edcnt.append(np.array([n], dtype=np.int32))
                tp += n
            qpts.append(qp); tpts.append(tp)
        # query-forward oriented arrays for searchsorted: positions must be ascending.
        qf = np.array(qpts); tf = np.array(tpts)
        edp = np.concatenate(edpos) if edpos else np.array([], dtype=np.int64)
        edc = np.concatenate(edcnt) if edcnt else np.array([], dtype=np.int32)
        # convert alignment-oriented query coords to forward coords relative positions
        arr.append((qs, qe, strand, tn, qf, tf, edp, edc))
    conv[qn] = arr

def process(name, c, p, ln):
    """return (tn, t0, t1, div) or None"""
    p0, p1 = p, p + ln - 1
    for qs, qe, strand, tn, qf, tf, edp, edc in conv.get(c, []):
        if qs <= p0 and p1 <= qe:
            # interpolate: qf is monotonic but may ascend or descend; use ascending copy
            if qf[0] > qf[-1]:
                qa, ta = qf[::-1].copy(), tf[::-1].copy()
            else:
                qa, ta = qf, tf
            def interp(pos):
                i = np.searchsorted(qa, pos)
                i = min(max(i, 1), len(qa) - 1)
                q0, q1, t0v, t1v = qa[i-1], qa[i], ta[i-1], ta[i]
                if q1 == q0: return int(t0v)
                return int(t0v + (t1v - t0v) * (pos - q0) // (q1 - q0))
            a, b = interp(p0), interp(p1)
            # divergence: edits with alignment-coord position in [p0, p1) forward interval
            lo, hi = (p0, p1 + 1)
            if len(edp):
                # edp are in alignment-oriented query coordinates; convert to forward: for '-' strand, forward pos = qs+qe - pos? no:
                # alignment-oriented coords already use forward coordinate VALUES of the contig (PAF qs/qe are forward),
                # just traversed backwards for '-' strand. so positions are comparable directly.
                m = (edp >= lo) & (edp < hi)
                dv = int(edc[m].sum())
            else:
                dv = 0
            return tn, min(a, b), max(a, b), dv
    return None

nohome = 0
with open(fq) as f, open(outp, "w") as out:
    while True:
        h = f.readline()
        if not h: break
        seq = f.readline(); f.readline(); f.readline()
        nm = h[1:].split()[0]
        _, c, p, s, e = nm.split("|")
        r = process(nm, c, int(p), len(seq.strip()))
        if r is None:
            nohome += 1
            out.write("%s\t.\t.\t.\t.\n" % nm)
        else:
            out.write("%s\t%s\t%d\t%d\t%d\n" % ((nm,) + r))
print("nohome:", nohome, flush=True)
print("wrote", outp)
