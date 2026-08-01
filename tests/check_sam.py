#!/usr/bin/env python3
"""Score a SAM file against the ground truth encoded in the read names.

Reads are named read<i>_<pos>, with <pos> an offset into the concatenated
reference.  A record counts as correct when its reported position lands within
`tolerance` bases of that offset.  Exits non-zero if fewer than `min_correct`
percent of reads were placed correctly.
"""
import sys
from collections import defaultdict

CHROM_OFFSET = {"chrA": 0, "chrB": 30000}


def main():
    sam_path, label, min_correct, tolerance = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])

    best = {}
    for line in open(sam_path):
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 4:
            continue
        name, flag, rname, pos = fields[0], int(fields[1]), fields[2], fields[3]
        truth = int(name.rsplit("_", 1)[1])
        if flag & 4:
            best.setdefault(name, False)
            continue
        actual = CHROM_OFFSET.get(rname, 0) + int(pos) - 1
        ok = abs(actual - truth) <= tolerance
        best[name] = best.get(name, False) or ok

    total = len(best)
    correct = sum(1 for v in best.values() if v)
    pct = 100.0 * correct / total if total else 0.0
    status = "PASS" if pct >= min_correct else "FAIL"
    print("  %-12s %s  %d/%d reads placed correctly (%.1f%%, need %.1f%%)"
          % (label, status, correct, total, pct, min_correct))
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    sys.exit(main())
