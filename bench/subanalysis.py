import numpy as np
subs_d, inds_d = {}, {}
for l in open("divdecomp.tsv"):
    f = l.rstrip().split("\t")
    rid = int(f[0].split("|")[0][1:])
    subs_d[rid] = int(f[1]); inds_d[rid] = int(f[2])
n = 20000000
subs = np.zeros(n, dtype=np.int32) - 1
inds = np.zeros(n, dtype=np.int32) - 1
for rid, s in subs_d.items():
    subs[rid] = s
for rid, x in inds_d.items():
    inds[rid] = x
orec0 = np.dtype([("mapped","u1"),("correct","u1"),("nm","<u2"),("pad","<u4")])
bestnm = np.full(n, 0xFFFF, dtype=np.uint32)
vok = np.zeros(n, dtype=bool); vmap = np.zeros(n, dtype=bool)
for p in range(1, 7):
    pt = np.memmap("v10p%d.bin" % p, dtype=orec0, mode="r", shape=(n,))
    mm = pt["mapped"].astype(bool); nm = pt["nm"].astype(np.uint32)
    better = mm & (nm < bestnm)
    vok[better] = pt["correct"].astype(bool)[better]; bestnm[better] = nm[better]; vmap |= mm
orec = np.dtype([("mapped","u1"),("correct","u1"),("nm","<u2"),("mq","<u2"),("pad","<u2")])
bb = np.memmap("bwamq.bin", dtype=orec, mode="r", shape=(n,))
bok = bb["correct"].astype(bool) & bb["mapped"].astype(bool)
out = open("subanalysis.txt", "w")
def w(s):
    print(s); out.write(s + "\n")
w("SUBSTITUTION-ONLY analysis (reads with zero indel bases in birth span):")
w("subs | n reads | v10 correct%% | bwa correct%% | gap pp")
pure = (inds == 0) & (subs >= 0)
for s in range(0, 16):
    sel = pure & (subs == s)
    nn = sel.sum()
    if nn < 50: continue
    vc = 100.0*(vok & vmap & sel).sum()/nn
    bc = 100.0*(bok & sel).sum()/nn
    w("%4d | %7d | %5.1f | %5.1f | %+.1f" % (s, nn, vc, bc, vc-bc))
w("")
w("composition of divergence: indel contribution per total-div band")
tot = (subs >= 0)
for lo, hi in ((0,0),(1,2),(3,5),(6,9),(10,14),(15,200)):
    span = tot & (subs + inds >= lo) & (subs + inds <= hi)
    nn = span.sum()
    if nn: w("total-div %2d-%2d: n=%7d, indel-free %5.1f%%, mean subs %.1f mean indel-bases %.1f" % (
        lo, hi, nn, 100.0*(span & (inds==0)).sum()/nn, subs[span].mean(), inds[span].mean()))
out.close()
w("wrote subanalysis.txt")
