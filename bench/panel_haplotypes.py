#!/usr/bin/env python3
"""Representation-independent panel check: apply the donor's phased panel genotypes
(SNVs and indels) to the reference around each cluster and look for the k-mers of the
called haplotype. Usage: panel_haplotypes.py support.tsv validated.tsv ref.fa tbi_dir"""
import sys, threading
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import pysam
K, PAD = 31, 300
support, validated, ref, tbi = sys.argv[1:5]
base = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/"
        "20201028_3202_phased/CCDG_14151_B01_GRM_WGS_2020-08-05_%s.filtered.shapeit2-duohmm-phased.vcf.gz")
label = {}
for l in open(support):
    f = l.split(); label[f[0]] = f[4]
calls = defaultdict(list)
for l in open(validated):
    f = l.split()
    if f[0] in label: calls[f[0]].append((f[1], int(f[2]) - 1, f[3], f[4]))
fa = pysam.FastaFile(ref)
seqs = {}
for c, v in calls.items():
    s = max(0, min(x[1] for x in v) - PAD)
    seqs[c] = (v[0][0], s, fa.fetch(v[0][0], s, max(x[1] for x in v) + PAD).upper())
local = threading.local()

def explained(v, start, seq, haps):
    alt = list(seq)
    for _, p, r, a in v:
        assert seq[p - start] == r, (p, r, seq[p - start])
        alt[p - start] = a
    alt = "".join(alt)
    return sum(any(alt[i:i + K] in h for h in haps for i in range(p - start - K + 1, p - start + 1))
               for _, p, _, _ in v)

def check(c):
    chrom, start, seq = seqs[c]
    for attempt in range(5):
        try:
            if not hasattr(local, "h"): local.h = {}
            if chrom not in local.h:
                t = pysam.TabixFile(base % chrom, index=f"{tbi}/{chrom}.tbi")
                local.h[chrom] = t, list(t.header)[-1].split("\t").index("HG01095")
            t, si = local.h[chrom]
            recs = [r.split("\t") for r in t.fetch(chrom, start, start + len(seq))]
            break
        except Exception as e:
            local.h.pop(chrom, None); err = e
    else:
        return c, None, 0, 0, str(err)
    haps, nvar, nindel = [], 0, 0
    for side in (0, 1):
        out, pos = [], start
        for r in sorted(recs, key=lambda r: int(r[1])):
            g = r[si].split(":")[0].replace("/", "|").split("|")[side]
            p = int(r[1]) - 1
            if g in "0." or p < pos or p + len(r[3]) > start + len(seq): continue
            a = r[4].split(",")[int(g) - 1]
            if a.startswith("<"): continue
            out += [seq[pos - start:p - start], a]; pos = p + len(r[3])
            nvar += 1; nindel += len(a) != len(r[3])
        haps.append("".join(out) + seq[pos - start:])
    return c, explained(calls[c], start, seq, haps), nvar, nindel, ""

print("cluster", "label", "chrom", "start", "end", "n_sub", "explained", "panel_alleles", "panel_indels", "error", sep="\t")
with ThreadPoolExecutor(12) as ex:
    for c, e, nv, ni, err in ex.map(check, calls):
        v = calls[c]
        print(c, label[c], v[0][0], v[0][1] + 1, v[-1][1] + 1, len(v), e, nv, ni, err, sep="\t", flush=True)
