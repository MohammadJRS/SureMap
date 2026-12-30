#!/usr/bin/env python3
"""Turn simscore.tsv into paper numbers + pgfplots coordinates for accuracy-by-divergence.
Usage: simfig.py simscore.tsv"""
import sys
rows = {}
hdr = None
for l in open(sys.argv[1]):
    f = l.split()
    if hdr is None: hdr = f; continue
    rows[int(f[0])] = dict(zip(hdr[1:], map(int, f[1:])))
labels = sorted({c.rsplit("_",1)[0] for c in hdr[1:]})
print("divergence-bin summary (correct% of mapped reads; unmapped share):")
for b in sorted(rows):
    r = rows[b]
    out = []
    for lb in labels:
        c, w, u = r.get(lb+"_correct",0), r.get(lb+"_wrong",0), r.get(lb+"_unmapped",0)
        n = c + w + u
        if n < 200: continue
        out.append("%s %.1f%% corr, %d reads" % (lb, 100.0*c/max(1,c+w), n))
    if out: print(" bin %2d: " % b + " | ".join(out))
print()
print("% pgfplots coordinates, correct/(correct+wrong) percent among reads with a lifted home")
for lb in labels:
    pts = []
    for b in sorted(rows):
        r = rows[b]
        c, w, u = r.get(lb+"_correct",0), r.get(lb+"_wrong",0), r.get(lb+"_unmapped",0)
        if c + w + u >= 200: pts.append("(%d,%.2f)" % (b, 100.0*c/max(1,c+w)))
    print("%% %s: " % lb + " ".join(pts))
# key comparison: where does exactness separation begin?
print()
for b in sorted(rows):
    r = rows[b]
    def acc(lb):
        c, w = r.get(lb+"_correct",0), r.get(lb+"_wrong",0)
        return 100.0*c/max(1,c+w) if c+w+ r.get(lb+"_unmapped",0) >= 200 else None
    a, bw = acc("v10"), acc("bwa")
    if a is not None and bw is not None:
        print("bin %2d: v10 %.1f  v3 %.1f  bwa %.1f   (v10-bwa %+.1f)" % (b, a, acc("v3") or -1, bw, a-bw))
