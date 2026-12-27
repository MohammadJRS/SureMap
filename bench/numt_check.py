import pysam
from collections import defaultdict
ref = pysam.FastaFile("ref.fa")
mito = ref.fetch("chrM").upper()
rows = [l.split() for l in open("panel.tsv")]
cl = defaultdict(list)
for r in rows: cl[r[0]].append(r)
def core(ch): return ch.startswith("chr") and (ch[3:].isdigit() or ch[3:] in ("X","Y"))
clean_np = {cid: cs for cid, cs in cl.items()
            if len(cs) >= 2 and all(r[7]=="confirmed" for r in cs) and core(cs[0][1])
            and all(10 <= int(r[9]) < 60 for r in cs) and all(r[12]=="not_in_panel" for r in cs)}
worst = 0.0; worstcid = None
for cid, cs in clean_np.items():
    ch = cs[0][1]
    pos = sorted(int(r[2]) for r in cs)
    a, b = pos[0] - 10, pos[-1] + 10
    g = list(ref.fetch(ch, a-1, b).upper())
    for r in cs:
        g[int(r[2]) - a] = r[4]
    seq = "".join(g); L = len(seq)
    best = 0
    for i in range(0, len(mito) - L + 1):
        same = sum(1 for x, y in zip(seq, mito[i:i+L]) if x == y)
        if same > best: best = same
    sim = best / L
    if sim > worst: worst, worstcid = sim, cid
    print(f"{cid}\t{ch}:{pos[0]}\tlen{L}\t{sim:.3f}", flush=True)
print(f"WORST {worst:.3f} at cluster {worstcid}")
