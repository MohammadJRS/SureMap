#!/usr/bin/env python3
"""Generate a synthetic reference and read sets for the end-to-end smoke test.

Every read is named read<i>_<pos>, where <pos> is the 0-based offset it was
drawn from in the concatenated reference.  run_tests.sh checks the aligner
against that ground truth.
"""
import random
import sys

random.seed(20260801)
BASES = "acgt"
REF_LEN = 60000


def rand_seq(n):
    return "".join(random.choice(BASES) for _ in range(n))


def mutate(seq, n_mis, n_indel):
    s = list(seq)
    for _ in range(n_mis):
        i = random.randrange(len(s))
        s[i] = random.choice([b for b in BASES if b != s[i]])
    for _ in range(n_indel):
        i = random.randrange(len(s))
        if random.random() < 0.5:
            s.insert(i, random.choice(BASES))
        else:
            del s[i]
    return "".join(s)


def revcomp(s):
    return s.translate(str.maketrans("acgt", "tgca"))[::-1]


def main(out):
    chr_a = rand_seq(REF_LEN // 2)
    chr_b = rand_seq(REF_LEN // 2)
    with open(out + "/ref.fa", "w") as f:
        for name, seq in (("chrA", chr_a), ("chrB", chr_b)):
            f.write(">%s\n" % name)
            for i in range(0, len(seq), 60):
                f.write(seq[i:i + 60] + "\n")

    genome = chr_a + chr_b

    def write_reads(path, count, length, n_mis, n_indel):
        with open(path, "w") as f:
            for i in range(count):
                pos = random.randrange(0, len(genome) - length)
                seq = mutate(genome[pos:pos + length], n_mis, n_indel)
                if random.random() < 0.5:
                    seq = revcomp(seq)
                f.write("@read%d_%d\n%s\n+\n%s\n" % (i, pos, seq, "I" * len(seq)))

    write_reads(out + "/short.fastq", 300, 50, 2, 0)
    write_reads(out + "/short_indel.fastq", 200, 60, 2, 1)
    write_reads(out + "/hard.fastq", 120, 100, 8, 2)
    write_reads(out + "/long.fastq", 40, 3000, 150, 120)


if __name__ == "__main__":
    main(sys.argv[1])
