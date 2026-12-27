#!/usr/bin/env python3
"""Compare minibwa placement of the difficult reads at the validated cluster positions.
Usage: mbwa_analyze.py mb.sam  (run in the real/ working directory)"""
import sys, re
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict

cigar_re = re.compile(r"(\d+)([MIDNSHP=X])")

rows = [l.split() for l in open("validated.tsv")]
panel = {}
try:
    for l in open("panel.tsv"):
        f = l.split()
        panel[(f[0], f[2])] = f[12]
except FileNotFoundError: pass
cl = defaultdict(list)
for r in rows: cl[r[0]].append(r)
def core(ch): return ch.startswith("chr") and (ch[3:].isdigit() or ch[3:] in ("X","Y"))
clean = {cid: cs for cid, cs in cl.items()
         if len(cs) >= 2 and all(r[7]=="confirmed" for r in cs) and core(cs[0][1])
         and all(10 <= int(r[9]) < 60 for r in cs)}

# chrom -> sorted list of positions; pos -> alts
poslist = {}
altof = defaultdict(dict)
windows = defaultdict(set)   # chrom -> set of 1kb bins overlapping cluster spans +- 100
for cid, cs in clean.items():
    ps = sorted(int(r[2]) for r in cs)
    ch = cs[0][1]
    for w in range((ps[0]-100)//1000, (ps[-1]+100)//1000 + 1):
        windows[ch].add(w)
    for r in cs:
        altof[ch][int(r[2])] = r[4]
for ch in altof: poslist[ch] = sorted(altof[ch])

stat = Counter()
cov = defaultdict(lambda: [Counter(), Counter()])

for line in open(sys.argv[1]):
    if line[0] == "@": continue
    f = line.split("\t", 11)
    if len(f) < 11: continue
    flag = int(f[1])
    if flag & 4: stat["unmapped"] += 1; continue
    if flag & 256 or flag & 2048: stat["secondary/supp"] += 1; continue
    stat["mapped"] += 1
    mapq = int(f[4])
    stat["mapq30+" if mapq >= 30 else "mapq10-29" if mapq >= 10 else "mapq1-9" if mapq >= 1 else "mapq0"] += 1
    cig = f[5]
    soft = hard = 0
    for n, op in cigar_re.findall(cig):
        if op == "S": soft += int(n)
        elif op == "H": hard += int(n)
    stat["clipped>=10" if soft + hard >= 10 else "mostly-endtoend"] += 1
    chrom = f[2]
    if chrom not in windows: continue
    start = int(f[3])
    if (start // 1000) not in windows[chrom] and ((start + 76) // 1000) not in windows[chrom]:
        # coarse check; do precise check below anyway via positions
        pass
    qseq = f[9]
    pl = poslist.get(chrom)
    if not pl or qseq == "*": continue
    rpos, qpos = start, 0
    for n, op in cigar_re.findall(cig):
        n = int(n)
        if op in "M=X":
            i = bisect_left(pl, rpos + 1)
            j = bisect_right(pl, rpos + n)
            for x in range(i, j):
                p = pl[x]
                qi = qpos + (p - rpos)
                if 0 <= qi < len(qseq):
                    b = qseq[qi].upper()
                    cov[(chrom, p)][0][b] += 1
                    if mapq >= 20: cov[(chrom, p)][1][b] += 1
            rpos += n; qpos += n
        elif op in "DN": rpos += n
        elif op in "IS": qpos += n

print("== minibwa global stats over the 6.8M difficult reads ==")
for k, v in stat.most_common(): print(f"  {k}: {v}")

out = open(sys.argv[2] if len(sys.argv) > 2 else "mbwa_cluster_support.tsv", "w")
summary = Counter()
for cid, cs in clean.items():
    pstat = "not_in_panel" if all(panel.get((r[0], r[2])) == "not_in_panel" for r in cs) else \
            "in_panel" if all(panel.get((r[0], r[2])) == "panel_alt" for r in cs) else "mixed"
    for r in cs:
        chrom, p, alt = r[1], int(r[2]), r[4]
        c = cov.get((chrom, p), [Counter(), Counter()])
        d = sum(c[0].values()); k = c[0].get(alt, 0)
        d20 = sum(c[1].values()); k20 = c[1].get(alt, 0)
        out.write("\t".join([cid, chrom, str(p), alt, pstat, str(k), str(d), str(k20), str(d20)]) + "\n")
        cat = "alt>=3" if k >= 3 else "alt1-2" if k >= 1 else "covered-no-alt" if d >= 5 else "no-coverage"
        summary[(pstat, cat)] += 1
out.close()
print("\n== (panel status, minibwa allele support): count of positions ==")
for k, v in sorted(summary.items(), key=lambda x: -x[1]): print("  ", k, v)
print("\ndone")
