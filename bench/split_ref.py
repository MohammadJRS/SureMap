#!/usr/bin/env python3
"""Split a FASTA into parts of about 650 Mb of sequence: split_ref.py ref.fa outdir"""
import sys
size, part, out = 0, 0, None
for line in open(sys.argv[1]):
    if line[0] == ">" and (out is None or size > 520e6):
        if out: out.close()
        part += 1; size = 0; out = open("%s/part%d.fa" % (sys.argv[2], part), "w")
    out.write(line)
    if line[0] != ">": size += len(line) - 1
print(part)
