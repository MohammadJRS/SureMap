#!/usr/bin/env python3
"""Is the called haplotype at the matching locus of a second assembly, or only elsewhere?
The locus is found from reference 31-mers in the flanks (0.3-10 kb away) that occur once in the
second assembly. Usage: t2t_locus.py support.tsv validated.tsv ref.fa other.fa.gz"""
import sys
from collections import Counter, defaultdict
src = open(__file__.replace("t2t_locus", "haplotype_origin")).read().split("def scan(path)")[0]
exec(src)
NEARBY = 50000
flank = {}
for c, v in calls.items():
    ch, a, b = v[0][0], v[0][1], v[-1][1]
    out = []
    for s, e in ((max(0, a - 10000), a - 300), (b + 300, b + 10000)):
        q = fa.fetch(ch, max(0, s), max(0, e)).upper()
        out += [q[i:i + K] for i in range(0, len(q) - K, 97) if set(q[i:i + K]) <= set("ACGT")]
    flank[c] = out
allq = sorted(set(query) | {k for f in flank.values() for k in f})
F = {k: (int(kmers(encode(k))[0][0]), int(kmers(rc(encode(k)))[0][0])) for k in allq}
targets = np.unique(np.array([x for p in F.values() for x in p], np.uint64))
prefilter = np.zeros(1 << 26, bool); M = np.uint64((1 << 26) - 1); prefilter[targets & M] = True
pos = defaultdict(list)
def do(name, seq):
    a = code[np.frombuffer(seq, np.uint8)]
    for i in range(0, len(a) - K + 1, 1 << 24):
        v, ok = kmers(a[i:i + (1 << 24) + K - 1])
        w = np.nonzero(ok & prefilter[v & M])[0]; w = w[np.isin(v[w], targets)]
        for x, p in zip(v[w].tolist(), w.tolist()):
            if len(pos[x]) < 200: pos[x].append((name, i + p))
buf, name = [], None
for l in gzip.open(other, "rb"):
    if l[:1] == b">":
        if buf: do(name, b"".join(buf))
        buf, name = [], l[1:].split()[0].decode()
    else: buf.append(l.rstrip())
do(name, b"".join(buf))
def where(k):
    f, r = F[k]; return pos.get(f, []) + (pos.get(r, []) if r != f else [])
print("cluster", "label", "n_sub", "flank_unique", "locus", "at_locus", "anywhere", "class", sep="\t")
for c, (ks, _) in info.items():
    u = [h[0] for h in map(where, flank[c]) if len(h) == 1]
    top = Counter((n, p // 25000) for n, p in u).most_common(1)
    if top and top[0][1] >= 5:
        n0, b0 = top[0][0]; near = sorted(p for n, p in u if n == n0 and abs(p // 25000 - b0) <= 1); p0 = near[len(near) // 2]
        at = sum(any(n == n0 and abs(p - p0) < NEARBY for k in q for n, p in where(k)) for q in ks); loc = f"{n0}:{p0}"
    else: at, loc = -1, "NA"
    anyw = sum(any(where(k) for k in q) for q in ks)
    cls = "unplaced" if at < 0 else "locus" if at == len(ks) else "elsewhere" if anyw == len(ks) else "partial" if anyw else "none"
    print(c, label[c], len(ks), len(u), loc, at, anyw, cls, sep="\t")
