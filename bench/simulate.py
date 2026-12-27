#!/usr/bin/env python3
"""Simulate single-end reads with known origin: simulate.py ref.fa out.fq count length error_rate [indel_fraction] [seed]

Names are r<i>|<contig>|<0-based start>|<strand>|<edits introduced>.
"""
import gzip, random, sys

ref, out, count, length, rate = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
indel = float(sys.argv[6]) if len(sys.argv) > 6 else 0.1
rng = random.Random(int(sys.argv[7]) if len(sys.argv) > 7 else 1)
op = gzip.open if ref.endswith(".gz") else open
genome, name = {}, None
for line in op(ref, "rt"):
    if line[0] == ">":
        name = line[1:].split()[0]
        genome[name] = []
    else:
        genome[name].append(line.strip().upper())
genome = {k: "".join(v) for k, v in genome.items()}
names, weights = list(genome), [len(v) for v in genome.values()]
comp = str.maketrans("ACGT", "TGCA")
with open(out, "w") as f:
    i = 0
    while i < count:
        c = rng.choices(names, weights)[0]
        p = rng.randrange(len(genome[c]) - length - 60)
        src = genome[c][p:p + length + 60]
        if src.strip("ACGT"):
            continue
        s, j, e = [], 0, 0
        while len(s) < length:
            if rng.random() < rate:
                e += 1
                if rng.random() < indel:
                    if rng.random() < 0.5:
                        s.append(rng.choice("ACGT"))
                    else:
                        j += 1
                    continue
                s.append(rng.choice([b for b in "ACGT" if b != src[j]]))
            else:
                s.append(src[j])
            j += 1
        s, strand = "".join(s), "+"
        if rng.random() < 0.5:
            s, strand = s.translate(comp)[::-1], "-"
        f.write("@r%d|%s|%d|%s|%d\n%s\n+\n%s\n" % (i, c, p, strand, e, s, "I" * length))
        i += 1
