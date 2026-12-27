#!/usr/bin/env python3
"""Compare the Figure 2 (SureMap 2017) haplotype with HG01095's own mtDNA.

check_figure2_mito.py HG01095.final.cram chr11+chrM.fa   (the CRAM may be a URL)
Offsets count from hg38 chr11:31555089 (hg19 chr11:31576636); alleles were read off the figure.
"""
import sys
from collections import Counter
import pysam
ref = pysam.FastaFile(sys.argv[2])
cram = pysam.AlignmentFile(sys.argv[1], "rc", reference_filename=sys.argv[2])
alts = {38: "A", 51: "G", 52: "G", 62: "G", 81: "A", 86: "G", 89: "T", 95: "A", 105: "G", 107: "T"}
h = list(ref.fetch("chr11", 31555088, 31555196).upper())
for o, a in alts.items(): h[o] = a
fig = "".join(h[35:108])[::-1].translate(str.maketrans("ACGT", "TGCA"))
begin, cols, n = 16298, [Counter() for _ in fig], 0
for r in cram.fetch("chrM", begin, begin + 73):
    if r.is_duplicate or r.reference_start > begin or r.reference_end < begin + 73: continue
    n += 1
    for q, p in r.get_aligned_pairs(matches_only=True):
        if begin <= p < begin + 73: cols[p - begin][r.query_sequence[q].upper()] += 1
    if n >= 2000: break
own = "".join(c.most_common(1)[0][0] for c in cols)
print("figure ", fig); print("HG01095", own)
print("reads %d, identical bases %d of 73, lowest consensus support %.1f%%"
      % (n, sum(a == b for a, b in zip(fig, own)), min(100.0 * c.most_common(1)[0][1] / sum(c.values()) for c in cols)))
