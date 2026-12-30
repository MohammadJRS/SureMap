#!/usr/bin/env python3
"""Score substitution clusters against the donor's own assembly (rules: NA18989_plan.md).
score_assembly.py out.tsv ref.fa hap1.fa.gz,hap2.fa.gz unassigned.fa.gz name=calls.tsv [name=calls.tsv ...]"""
import sys, gzip, bisect
from collections import Counter, defaultdict
import numpy as np, pysam
K, WINDOW = 31, 50000
out, ref, haps, extra = sys.argv[1], pysam.FastaFile(sys.argv[2]), sys.argv[3].split(","), sys.argv[4]
code = np.full(256, 4, np.uint8)
for i, b in enumerate(b"ACGT"): code[b] = i; code[b + 32] = i
comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s[::-1].translate(comp)

def kmers(a):
    n = len(a) - K + 1
    parts, have = {1: (a & 3).astype(np.uint64)}, 1
    while have * 2 <= K:
        p = parts[have]; parts[have * 2] = (p[:-have] << np.uint64(2 * have)) | p[have:]; have *= 2
    v, done = None, 0
    for w in sorted(parts, reverse=True):
        if K - done >= w:
            p = parts[w][done:done + n]; v = p.copy() if v is None else (v << np.uint64(2 * w)) | p; done += w
    bad = np.concatenate(([0], np.cumsum(a > 3)))
    return v, bad[K:] == bad[:-K]
def value(s):
    x = 0
    for c in s: x = x * 4 + "ACGT".index(c)
    return x

sets = {}
for arg in sys.argv[5:]:
    name, path = arg.split("="); d = defaultdict(list)
    for l in open(path):
        f = l.split(); d[f[0]].append((f[1], int(f[2]) - 1, f[3], f[4]))
    sets[name] = {tuple(v) for v in d.values() if len(v) >= 2}
clusters = sorted(set().union(*sets.values())); info = {}
for v in clusters:
    ch, a, b, n = v[0][0], v[0][1], v[-1][1], ref.get_reference_length(v[0][0])
    s = max(0, a - 10000); seq = ref.fetch(ch, s, min(n, b + 10000)).upper(); alt = list(seq)
    for _, p, r, x in v: assert seq[p - s] == r; alt[p - s] = x
    alt = "".join(alt); ok = lambda k: len(k) == K and not k.strip("ACGT")
    subs = [[k for i in range(max(0, p - s - K + 1), p - s + 1) for k in [alt[i:i + K]] if ok(k)] for _, p, _, _ in v]
    A, B = a - s, b - s
    flank = [k for i in list(range(0, A - 300, 97)) + list(range(B + 300, len(seq) - K, 97)) for k in [seq[i:i + K]] if ok(k)]
    info[v] = subs, flank, seq, A, B
want = {}
for subs, flank, *_ in info.values():
    for k in flank + [k for q in subs for k in q]:
        if k not in want: want[k] = (value(k), value(rc(k)))
targets = np.unique(np.array([x for p in want.values() for x in p], np.uint64))
M = np.uint64((1 << 26) - 1); pre = np.zeros(1 << 26, bool); pre[targets & M] = True
print(len(clusters), "distinct clusters,", len(targets), "k-mers", flush=True)

def scan(path):
    pos = defaultdict(list)
    def do(name, seq):
        a = code[np.frombuffer(seq, np.uint8)]
        for i in range(0, len(a) - K + 1, 1 << 24):
            v, good = kmers(a[i:i + (1 << 24) + K - 1]); w = np.nonzero(good & pre[v & M])[0]; w = w[np.isin(v[w], targets)]
            for x, p in zip(v[w].tolist(), w.tolist()):
                if len(pos[x]) < 3: pos[x].append((name, i + p))
        print("  contig", name, len(seq), "k-mers stored", len(pos), flush=True)
    buf, name = [], None
    print("scanning", path, flush=True)
    for l in gzip.open(path, "rb"):
        if l[:1] == b">":
            if buf: do(name, b"".join(buf))
            buf, name = [], l[1:].split()[0].decode()
        else: buf.append(l.rstrip())
    do(name, b"".join(buf)); return pos
def hits(pos, k):
    f, r = want[k]; return pos.get(f, []) + (pos.get(r, []) if r != f else [])

def gap(win, seq, A, B):
    """net insertion (+) or deletion (-) in the window, between unique anchors within 100-400 bp of the cluster"""
    def anchor(rng):
        for i in rng:
            k = seq[i:i + K]
            if i >= 0 and len(k) == K and win.count(k) == 1 and seq.count(k) == 1: return i, win.index(k)
    l, r = anchor(range(A - 100 - K, A - 400, -3)), anchor(range(B + 100, B + 400, 3))
    return (r[1] - l[1]) - (r[0] - l[0]) if l and r else None

state = {v: dict(sub=[False] * len(v), any=[False] * len(v), placed=0, gaps=[]) for v in clusters}
for path in haps + [extra]:
    pos = scan(path); fa = pysam.FastaFile(path) if path != extra else None
    for v, (subs, flank, seq, A, B) in info.items():
        st = state[v]
        for i, q in enumerate(subs): st["any"][i] |= any(hits(pos, k) for k in q)
        if not fa: continue
        u = [h[0] for h in (hits(pos, k) for k in flank) if len(h) == 1]
        top = Counter((n, p // 25000) for n, p in u).most_common(1)
        if not top or top[0][1] < 5: continue
        (n0, b0), _ = top[0]; near = sorted(p for n, p in u if n == n0 and abs(p // 25000 - b0) <= 1); p0 = near[len(near) // 2]
        win = fa.fetch(n0, max(0, p0 - WINDOW), p0 + WINDOW).upper()
        if sum(k in win for k in flank) < sum(rc(k) in win for k in flank): win = rc(win)
        st["placed"] += 1; here = [any(k in win for k in q) for q in subs]
        st["sub"] = [x or y for x, y in zip(st["sub"], here)]; st["gaps"].append((all(here), gap(win, seq, A, B)))
    print("placed", sum(s["placed"] > 0 for s in state.values()), "clusters after", path, flush=True)
    print("scanned", path, flush=True)

def verdict(st):
    if not st["placed"]: return "unplaced"
    return "true" if all(st["sub"]) else "misplaced" if all(st["any"]) else "false"
rows = {}
with open(out, "w") as f:
    print("chrom", "start", "end", "n_sub", "verdict", "haplotypes_placed", "carrier_gap", "gaps", *sets, sep="\t", file=f)
    for v in clusters:
        st = state[v]; carrier = [g for h, g in st["gaps"] if h]
        # an indel counts if the haplotype carrying the call has one, or any haplotype when no single one carries it
        g = carrier or [g for _, g in st["gaps"]]; indel = "yes" if any(g) and all(x != 0 for x in g) else "unknown" if None in g and 0 not in g else "no"
        rows[v] = verdict(st), indel
        print(v[0][0], v[0][1] + 1, v[-1][1] + 1, len(v), rows[v][0], st["placed"], indel, ",".join(map(str, (x for _, x in st["gaps"]))), *(int(v in s) for s in sets.values()), sep="\t", file=f)
import pickle; pickle.dump((sets, rows), open(out + ".pkl", "wb"))
for n, s in sets.items():
    c = Counter(rows[v][0] for v in s); d = Counter(rows[v] for v in s); placed = len(s) - c["unplaced"]
    print(n, len(s), dict(c), "precision %.1f%%" % (100 * c["true"] / max(1, placed)), "| true with indel nearby", d["true", "yes"], "unknown", d["true", "unknown"])
