#!/usr/bin/env python3
"""Check the ELP4 cluster of Figure 2 (SureMap 2017) in 30x WGS of the same person, HG01095."""
import sys
from collections import Counter
import pysam
cram = sys.argv[1] if len(sys.argv) > 1 else "https://ftp.sra.ebi.ac.uk/vol1/run/ERR324/ERR3241819/HG01095.final.cram"
f = pysam.AlignmentFile(cram, "rc", reference_filename=sys.argv[2])
start = 31555088                       # hg38, 0-based = hg19 chr11:31576636
alts = {32: "G", 38: "A", 51: "G", 52: "G", 62: "G", 81: "A", 86: "G", 89: "T", 95: "A", 105: "G"}  # offsets, read off the figure
ref = pysam.FastaFile(sys.argv[2]).fetch("chr11", start, start + 108).upper()
reads = [r for r in f.fetch("chr11", start - 300, start + 408) if not r.is_duplicate]
over = [r for r in reads if r.reference_end and r.reference_start < start + 108 and r.reference_end > start and not r.is_unmapped]
print("primary/any reads over window:", len(over), " mapq", Counter(r.mapping_quality for r in over).most_common(5))
print("clipped >=10:", sum(any(o in (4, 5) and n >= 10 for o, n in r.cigartuples) for r in over), " unmapped with mapped mate nearby:", sum(r.is_unmapped for r in reads))
print("NM", sorted(Counter(r.get_tag("NM") for r in over if r.has_tag("NM")).items()))
for off, alt in alts.items():
    c = Counter()
    for r in over:
        for q, p in r.get_aligned_pairs(matches_only=True):
            if p == start + off: c[r.query_sequence[q].upper()] += 1
    print("hg38 chr11:%d ref %s figure alt %s  pileup %s" % (start + off + 1, ref[off], alt, dict(c)))
def signature(s):   # alt haplotype between offsets 52 and 95, no indel there
    h = list(ref[45:100])
    for o, a in alts.items():
        if 45 <= o < 100: h[o - 45] = a
    h = "".join(h); return h
h = signature(None); rc = h[::-1].translate(str.maketrans("ACGT", "TGCA"))
print("alternate haplotype", h)
best = lambda s: min((sum(a != b for a, b in zip(s[i:i + 55], x)) for x in (h, rc) for i in range(max(0, len(s) - 54))), default=99)
near = [(best(r.query_sequence or ""), r.query_name, r.is_unmapped, r.cigarstring) for r in reads]
print("reads carrying the haplotype (<=2 mismatches):", [n for n in near if n[0] <= 2][:20])
