#!/usr/bin/env python3
"""Check suremap against exhaustive dynamic programming on a small repetitive genome.

For every read, on both strands, Sellers' algorithm gives the edit distance at
every reference end position. suremap must report the same minimum, cover every
optimal end position with a hit, and emit CIGARs whose cost equals NM.
"""
import random, re, subprocess, sys, os

exe, work = sys.argv[1], sys.argv[2]
rng = random.Random(7)
rnd = lambda n: "".join(rng.choice("ACGT") for _ in range(n))


def mutate(s, rate):
    out = []
    for c in s:
        x = rng.random()
        if x < rate * 0.6: out.append(rng.choice([b for b in "ACGT" if b != c]))
        elif x < rate * 0.8: out.append(c + rng.choice("ACGT"))
        elif x >= rate: out.append(c)
    return "".join(out)


unit = rnd(170)
contigs = {
    "c1": rnd(1500) + "".join(mutate(unit, 0.03) for _ in range(8)) + "N" * 20 + rnd(400) + "CA" * 60 + rnd(300),
    "c2": rnd(500) + "A" * 80 + mutate(unit, 0.1) + rnd(700) + "N" + rnd(200),
}
comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]
fa, fq = work + "/bf.fa", work + "/bf.fq"
with open(fa, "w") as f:
    for k, v in contigs.items(): f.write(">%s\n%s\n" % (k, v))
reads = []
while len(reads) < 400:
    c = contigs[rng.choice(list(contigs))]
    L = rng.choice([20, 33, 64, 100])
    p = rng.randrange(len(c) - L)
    s = mutate(c[p:p + L], rng.choice([0, 0.02, 0.05, 0.1]))
    if rng.random() < 0.05: s = rnd(L)
    if "N" in s or not s: continue
    if rng.random() < 0.2:
        for _ in range(rng.randrange(1, 4)):
            i = rng.randrange(len(s)); s = s[:i] + "N" + s[i + 1:]
    reads.append(rc(s) if rng.random() < 0.5 else s)
with open(fq, "w") as f:
    for i, r in enumerate(reads): f.write("@%d\n%s\n+\n%s\n" % (i, r, "I" * len(r)))


def ends(read, ref):
    """Edit distance of read against the best substring of ref ending at each position."""
    col, out = list(range(len(read) + 1)), []
    for c in ref:
        prev, col = col, [0]
        for i, b in enumerate(read):
            # N never matches and may not be crossed at all
            col.append(99 if c == "N" else min(prev[i] + (b != c or b == "N"), prev[i + 1] + 1, col[i] + 1))
        out.append(col[-1])
        if c == "N": col = list(range(len(read) + 1))
    return out


subprocess.check_call([exe, "index", fa, work + "/bf.idx"], stderr=subprocess.DEVNULL)
fails = 0
for v in (0, 2, 5, 9):
    sam = subprocess.check_output([exe, "map", "-a", "-v", str(v), work + "/bf.idx", fq], stderr=subprocess.DEVNULL).decode()
    got = {}
    for line in sam.splitlines():
        if line[0] == "@": continue
        f = line.split("\t")
        if int(f[1]) & 4: continue
        nm = next(int(t[5:]) for t in f[11:] if t.startswith("NM"))
        strand, read = int(f[1]) & 16, reads[int(f[0])]
        q, ref, rp, qp, cost = rc(read) if strand else read, contigs[f[2]], int(f[3]) - 1, 0, 0
        for n, o in re.findall(r"(\d+)([MID])", f[5]):
            n = int(n)
            if o == "M":
                cost += sum(a != b for a, b in zip(q[qp:qp + n], ref[rp:rp + n])); qp += n; rp += n
            elif o == "I": cost += n; qp += n
            else: cost += n; rp += n
        if cost != nm or qp != len(q):
            fails += 1; print("bad CIGAR v=%d read %s" % (v, f[0]), line)
        got.setdefault(int(f[0]), []).append((nm, f[2], strand, int(f[3]) - 1, rp - 1))
    for i, r in enumerate(reads):
        true = [(d, c, s, e) for c, ref in contigs.items() for s, x in ((0, r), (16, rc(r))) for e, d in enumerate(ends(x, ref))]
        best = min(t[0] for t in true)
        hits = got.get(i, [])
        if best > v or best >= len(r):
            if hits and best > v: fails += 1; print("unexpected hit", v, i)
            continue
        if not hits or min(h[0] for h in hits) != best:
            fails += 1; print("wrong distance v=%d read %d: true %d got %s" % (v, i, best, hits[:2])); continue
        for d, c, s, e in true:
            if d == best and not any(h[1] == c and h[2] == s and abs(h[4] - e) <= 2 * best + 1 for h in hits):
                fails += 1; print("missed location v=%d read %d %s end %d (d=%d)" % (v, i, c, e, best)); break
print("brute force: %d reads x 4 budgets, %d failures" % (len(reads), fails))
sys.exit(fails > 0)
