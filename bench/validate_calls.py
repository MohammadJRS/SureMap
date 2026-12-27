#!/usr/bin/env python3
"""Look for each called substitution in whole-genome data of the same person.

validate_calls.py calls.tsv ref.fa wgs.cram out.tsv wgs.crai
confirmed: >= 3 reads and >= 10% of bases show the alternative; absent: >= 10 bases, fewer than 2
alternatives; otherwise unclear;
unread: the file could not be read. Counts every aligned read with MAPQ >= 0 and, separately, MAPQ >= 20.
"""
import sys, time
from collections import Counter, defaultdict
import pysam
calls = [l.split() for l in open(sys.argv[1])]
regions = defaultdict(list)
for c in calls: regions[c[0]].append(c)
from concurrent.futures import ThreadPoolExecutor


def pile(cs):
    """Allele counts at the calls of one cluster: {pos: [all reads, MAPQ >= 20]}, or None if the data could not be read."""
    chrom, a, b = cs[0][1], int(cs[0][2]) - 1, int(cs[-1][2])
    for attempt in range(6):
        piles, n = {int(c[2]) - 1: [Counter(), Counter()] for c in cs}, 0
        try:
            cram = pysam.AlignmentFile(sys.argv[3], "rc", reference_filename=sys.argv[2], index_filename=sys.argv[5])
            for r in cram.fetch(chrom, a, b):
                if r.is_duplicate or r.is_unmapped or r.is_supplementary or r.is_secondary: continue
                n += 1
                if n > 3000: break
                for q, p in r.get_aligned_pairs(matches_only=True):
                    if p in piles:
                        x = r.query_sequence[q].upper(); piles[p][0][x] += 1
                        if r.mapping_quality >= 20: piles[p][1][x] += 1
            return piles
        except (OSError, ValueError) as e:
            time.sleep(2 + 3 * attempt)
    return None


out, tally, byc = open(sys.argv[4], "w"), Counter(), defaultdict(list)
with ThreadPoolExecutor(8) as pool:
    for cs, piles in zip(regions.values(), pool.map(pile, regions.values())):
        for c in cs:
            if piles is None: v, x = "unread", [Counter(), Counter()]
            else: x = piles[int(c[2]) - 1]
            d = sum(x[0].values()); k = x[0][c[4]]
            if piles is not None:
                v = "confirmed" if k >= 3 and k >= 0.1 * d else "absent" if d >= 10 and k < 2 else "unclear"
            tally[v] += 1; byc[c[0]].append(v)
            out.write("\t".join(c + [v, str(k), str(d), str(x[1][c[4]]), str(sum(x[1].values()))]) + "\n")
out.close()
print("calls:", dict(tally))
print("clusters: all confirmed %d, some %d, none %d" % (sum(all(v == "confirmed" for v in x) for x in byc.values()),
      sum(any(v == "confirmed" for v in x) and not all(v == "confirmed" for v in x) for x in byc.values()),
      sum(not any(v == "confirmed" for v in x) for x in byc.values())))
