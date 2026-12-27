#!/usr/bin/env python3
"""For each call in validated.tsv, check the 1000G phased panel: does HG01095 carry that alt?
Classes: panel_alt (carries exact alt), panel_ref (genotyped, no alt), not_in_panel, no_panel_chr.
Writes panel.tsv and prints a summary cross-tabulation with the validation verdicts."""
import sys, time
from collections import Counter, defaultdict
import pysam
from concurrent.futures import ThreadPoolExecutor

base = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_phased/"
def url(c): return base + f"CCDG_14151_B01_GRM_WGS_2020-08-05_chr{c}.filtered.shapeit2-duohmm-phased.vcf.gz"

rows = [l.split() for l in open("validated.tsv")]
clusters = defaultdict(list)
for r in rows: clusters[r[0]].append(r)

import threading
_local = threading.local()
def get(c):
    if not hasattr(_local, "handles"): _local.handles, _local.si = {}, {}
    if c not in _local.handles:
        _local.handles[c] = pysam.TabixFile(url(c), index=f"panel/chr{c}.tbi")
        _local.si[c] = list(_local.handles[c].header)[-1].split().index("HG01095")
    return _local.handles[c], _local.si[c]

def check(cs):
    """cs: rows of one cluster. Returns list of classes in same order."""
    chrom = cs[0][1]
    if not chrom.startswith("chr") or chrom[3:] not in [str(x) for x in range(1,23)]:
        return ["no_panel_chr"] * len(cs)
    cnum = chrom[3:]
    try:
        t, si = get(cnum)
    except Exception:
        return ["no_panel_chr"] * len(cs)
    pos = sorted(int(r[2]) for r in cs)
    out = {}
    for attempt in range(4):
        try:
            found = defaultdict(list)
            for line in t.fetch(chrom, pos[0]-1, pos[-1]):
                f = line.split()
                found[int(f[1])].append(f)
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
                out[p] = v
            return [out[int(r[2])] for r in cs]
        except Exception:
            time.sleep(1 + attempt)
    return ["unread"] * len(cs)

with ThreadPoolExecutor(6) as pool:
    results = list(pool.map(check, clusters.values()))

out = open("panel.tsv", "w")
cross = Counter()
for (cid, cs), classes in zip(clusters.items(), results):
    for r, v in zip(cs, classes):
        out.write("\t".join(r + [v]) + "\n")
        cross[(r[7], v)] += 1
out.close()
print("(validation, panel) counts:")
for k, n in sorted(cross.items(), key=lambda x: -x[1]):
    print(" ", k, n)
