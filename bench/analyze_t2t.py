#!/usr/bin/env python3
"""Final analysis of the T2T experiment once score.tsv exists: analyze_t2t.py workdir"""
import pickle, sys
from collections import Counter, defaultdict
sys.path.insert(0, ".")
d = sys.argv[1] if len(sys.argv) > 1 else "work/t2t"
sets, rows = pickle.load(open(d + "/score.tsv.pkl", "rb"))
sm, b20, b0 = sets["sm"], sets["bwa20"], sets["bwa0"]

def true(s): return {v for v in s if rows[v][0] == "true"}
def clean(s): return {v for v in true(s) if rows[v][1] != "yes"}
def near(v, o): return any(abs(w[0][1] - v[0][1]) < 200 and w[0][0] == v[0][0] for w in o)

Tsm, Tb20 = true(sm), true(b20)
print("== overall ==")
for n, s in [("sm", sm), ("bwa20", b20), ("bwa0", b0)]:
    c = Counter(rows[v][0] for v in s); pl = len(s) - c["unplaced"]
    print("%s: %d clusters, true %d (%.1f%%), misplaced %d, false %d, unplaced %d" % (n, len(s), c["true"], 100 * c["true"] / max(1, pl), c["misplaced"], c["false"], c["unplaced"]))
print("sm true %d, bwa20 true %d, shared-locus %d" % (len(Tsm), len(Tb20), sum(near(v, Tb20) for v in Tsm)))
onlysm = {v for v in Tsm if not near(v, Tb20)}
print("sm-only true: %d (clean %d, indel-assoc %d)" % (len(onlysm), sum(rows[v][1] != "yes" for v in onlysm), sum(rows[v][1] == "yes" for v in onlysm)))
onlyb = {v for v in Tb20 if not near(v, Tsm)}
print("bwa-only true: %d" % len(onlyb))
print()
print("== region breakdown of sm-only TRUE clusters ==")
def region(v):
    c, p = v[0][0], v[0][1]
    if c == "chr6" and 28e6 < p < 34e6: return "HLA/MHC (chr6:28-34Mb)"
    if c == "chr17" and 43e6 < p < 46e6: return "17q21 inversion zone"
    return None
reg = Counter(region(v) or "other" for v in onlysm)
print(dict(reg))
hlasm = {v for v in onlysm if region(v) and "HLA" in region(v)}
print("HLA sm-only true clusters:", len(hlasm))
print()
print("== per-locus examples of clean sm-only true (first 12) ==")
n = 0
for v in sorted(onlysm):
    if rows[v][1] == "yes": continue
    print(v[0][0], v[0][1], len(v), "subs", region(v) or "")
    n += 1
    if n >= 12: break
