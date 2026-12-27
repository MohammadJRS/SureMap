import pysam
ref = "bwa_ref.fa"
# ensure fasta index exists
try:
    pysam.faidx(ref)
except Exception as e:
    print("faidx:", e)
cram = pysam.AlignmentFile(
    "https://s3.amazonaws.com/1000genomes/1000G_2504_high_coverage/data/ERR3241819/HG01095.final.cram",
    "rc", reference_filename=ref, index_filename="../HG01095.final.cram.crai")
out = pysam.AlignmentFile("locus.bam", "wb", template=cram)
n = 0
for r in cram.fetch("chr1", 36318600, 36321000):
    out.write(r); n += 1
out.close()
pysam.index("locus.bam")
print("extracted", n, "reads")
