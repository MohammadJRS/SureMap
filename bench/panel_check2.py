#!/usr/bin/env python3
"""Priority-ordered, incremental panel check. Same logic as panel_check.py but:
- processes high-value clusters first (multi-substitution confirmed, then the rest)
- writes each result line immediately (resumable, crash-safe)
- 16 threads with thread-local tabix handles"""
import sys, time, threading
from collections import Counter, defaultdict
import pysam
from concurrent.futures import ThreadPoolExecutor

base = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/"
def url(c): return base + f"CCDG_14151_B01_GRM_WGS_2020-08-05_chr{c}.filtered.shapeit2-duohmm-phased.vcf.gz"

rows = [l.split() for l in open("validated.tsv")]
clusters = defaultdict(list)
for r in rows: clusters[r[0]].append(r)

done = set()
try:
    for line in open("panel.tsv"):
        done.add(line.split("\t")[0] + "|" + line.split("\t")[2])
except FileNotFoundError: pass

def prio(item):
    cid, cs = item
    allconf = all(r[7]=="confirmed" for r in cs)
    nconf = sum(r[7]=="confirmed" for r in cs)
    # multi-confirmed first, then by confirmed count desc
    return (len(cs) >= 2 and allconf, nconf, len(cs))

todo = [(cid, cs) for cid, cs in clusters.items()
        if any((cid + "|" + r[2]) not in done for r in cs)]
todo.sort(key=prio, reverse=True)
print(f"clusters total {len(clusters)}, todo {len(todo)}", flush=True)

_local = threading.local()
def get(c):
    if not hasattr(_local, "handles"): _local.handles, _local.si = {}, {}
    if c not in _local.handles:
        _local.handles[c] = pysam.TabixFile(url(c), index=f"panel/chr{c}.tbi")
        _local.si[c] = list(_local.handles[c].header)[-1].split().index("HG01095")
    return _local.handles[c], _local.si[c]

lock = threading.Lock()
out = open("panel.tsv", "a")
cross = Counter()

def check(item):
    cid, cs = item
    chrom = cs[0][1]
    cnum = chrom[3:] if chrom.startswith("chr") else ""
    if cnum not in [str(x) for x in range(1,23)]:
        res = [(r, "no_panel_chr") for r in cs]
    else:
        pos = sorted(int(r[2]) for r in cs)
        res = None
        for attempt in range(4):
            try:
                t, si = get(cnum)
                found = defaultdict(list)
                for line in t.fetch(chrom, pos[0]-1, pos[-1]):
                    f = line.split()
                    found[int(f[1])].append(f)
                res = []
                for r in cs:
                    p, alt = int(r[2]), r[4]
                    v = "not_in_panel"
                    for f in found.get(p, []):
                        alts = f[4].split(",")
                        gt = f[si].split(":")[0].replace("|","/").split("/")
                        if alt in alts:
                            ai = str(alts.index(alt) + 1)
                            if ai in gt: v = "panel_alt"
                            elif v == "not_in_panel": v = "panel_ref"
                        elif v == "not_in_panel" and any(g not in ("0",".") for g in gt):
                            v = "panel_ref"
                    res.append((r, v))
                break
            except Exception:
                time.sleep(1 + attempt)
        if res is None: res = [(r, "unread") for r in cs]
    with lock:
        for r, v in res:
            out.write("\t".join(r + [v]) + "\n")
            cross[(r[7], v)] += 1
        out.flush()
    return len(res)

with ThreadPoolExecutor(16) as pool:
    n = 0
    for _ in pool.map(check, todo):
        n += 1
        if n % 500 == 0: print(f"{n}/{len(todo)} clusters done", flush=True)
out.close()
print("DONE panel check")
print("(validation, panel) counts:")
for k, nn in sorted(cross.items(), key=lambda x: -x[1]):
    print(" ", k, nn)
