#!/usr/bin/env python3
"""Score mapper placement accuracy on reads simulated from a real assembly.

simscore.py score-out.txt truth.fq asm-vs-ref.paf[.gz ...] name=reads.sam [name=reads.sam ...]

Read names (from simulate.py): r<i>|<contig>|<start0>|<strand>|<errors>
PAF needs cg cigars with =/X (minimap2 --eqx). Each read's true origin window is
lifted to reference coordinates; correctness = primary SAM alignment overlaps the
lifted span by at least half, same chromosome. Divergence = donor-vs-reference
edit count over the read span. Reads with no aligned home are excluded from the
accuracy rates and counted separately.
"""
import sys, gzip, re
from collections import defaultdict

outp, fq = sys.argv[1], sys.argv[2]
pafs, rest = [], []
for a in sys.argv[3:]:
    (pafs if "=" not in a else rest).append(a)

cigre = re.compile(r"(\d+)([MIDNSHP=X])")
blocks = defaultdict(list)
for path in pafs:
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for l in fh:
            f = l.split("\t")
            if len(f) < 12: continue
            cg = next((t[5:] for t in f[12:] if t.startswith("cg:Z:")), None)
            if cg is None: continue
            if not any(t == "tp:A:P" for t in f[12:]): continue
            blocks[f[0]].append((int(f[2]), int(f[3]), f[4], f[5], int(f[7]), cg))

conv = {}
for qn, bl in blocks.items():
    arr = []
    for qs, qe, strand, tn, ts, cg in sorted(bl):
        # cigar consumes query in alignment direction: forward coords advance for '+', retreat for '-'
        qp, tp = (qs, ts) if strand == "+" else (qe, ts)
        step = 1 if strand == "+" else -1
        pts, ed = [(qp, tp)], {}
        for n, op in cigre.findall(cg):
            n = int(n)
            if op in "=XM":
                if op == "X":
                    for k in range(n): ed[qp + step * k] = ed.get(qp + step * k, 0) + 1
                qp += step * n; tp += n
            elif op == "I":
                for k in range(n): ed[qp + step * k] = ed.get(qp + step * k, 0) + 1
                qp += step * n
            elif op in "DN":
                ed[qp] = ed.get(qp, 0) + n; tp += n
            pts.append((qp, tp))
        arr.append((qs, qe, strand, tn, pts, ed))
    conv[qn] = arr

def liftspan(qn, p0, p1):
    """lift query-forward interval endpoints to target span; None if not consistently liftable"""
    for qs, qe, strand, tn, pts, ed in conv.get(qn, []):
        if qs <= p0 and p1 <= qe:
            out = []
            for pos in (p0, p1):
                hit = None
                for (q0, t0), (q1, t1) in zip(pts, pts[1:]):
                    lo, hi = min(q0, q1), max(q0, q1)
                    if lo <= pos <= hi and q1 != q0:
                        hit = t0 + (t1 - t0) * (pos - q0) // (q1 - q0); break
                if hit is None: return None
                out.append(hit)
            return tn, min(out), max(out), strand
    return None

def divergence(qn, p0, p1):
    for qs, qe, strand, tn, pts, ed in conv.get(qn, []):
        if qs <= p0 and p1 <= qe:
            return sum(v for p, v in ed.items() if p0 <= p < p1)
    return None

truth = {}
with open(fq) as f:
    while True:
        h = f.readline()
        if not h: break
        seq, plus, qual = f.readline(), f.readline(), f.readline()
        _, c, p, s, e = h[1:].split()[0].split("|")
        truth[h[1:].split()[0]] = (c, int(p), s, len(seq.strip()))
print(len(truth), "reads", flush=True)

info, nohome, untest = {}, 0, 0
for name, (c, p, s, ln) in truth.items():
    sp = liftspan(c, p, p + ln - 1)
    dv = divergence(c, p, p + ln)
    if sp is None or dv is None:
        nohome += 1; continue
    info[name] = (sp, dv)
print("excluded: no single aligned home in reference:", nohome, flush=True)

rows = {}
for arg in rest:
    label, sam = arg.split("=")
    stat = defaultdict(lambda: [0, 0, 0])
    for l in open(sam):
        if l[0] == "@": continue
        f = l.split("\t", 5)
        if int(f[1]) & 0x900: continue
        name = f[0]
        if name not in info: continue
        (tn, t0, t1, ts), dv = info[name]
        b = min(dv, 15)
        if int(f[1]) & 4:
            stat[b][2] += 1; continue
        # alignment span on reference (use mate-unaware approx: len of query consuming cigar)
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
        label, tot[0], 100.0 * tot[0] / max(1, n), tot[1], 100.0 * tot[1] / max(1, n), tot[2], 100.0 * tot[2] / max(1, n)), flush=True)

with open(outp, "w") as o:
    hdr = ["div"]
    for label in sorted(rows): hdr += [label + "_correct", label + "_wrong", label + "_unmapped"]
    print("\t".join(hdr), file=o)
    for b in range(16):
        line = [str(b)]
        for label in sorted(rows): line += [str(x) for x in rows[label].get(b, [0, 0, 0])]
        print("\t".join(line), file=o)
print("wrote", outp)
