#!/bin/bash
# Genome-wide re-analysis of SRR099983 in 16 GB: srr099983.sh <dir with ref.fna.gz r1.fq.gz r2.fq.gz> <suremap> <python with pysam>
# 1. drop every read within 3 edits of any reference location; 2. map the rest with up to 10 edits
# against each part of the reference, in heuristic mode (-c 1000); 3. merge, call, validate in ERR3241819 (same person, 30x WGS).
set -eo pipefail
H=$(cd "$(dirname "$0")" && pwd); cd "$1"; SM=$2; PY=$3; T=${THREADS:-8}
CRAM=https://s3.amazonaws.com/1000genomes/1000G_2504_high_coverage/data/ERR3241819/HG01095.final.cram
c++ -O2 -o sam_unmapped "$H/sam_unmapped.cpp"
[ -f ref.fa ] || { gzip -dc ref.fna.gz > ref.tmp; mv ref.tmp ref.fa; }
N=$(python3 "$H/split_ref.py" ref.fa .); echo "parts $N"
for m in 1 2; do
  for p in $(seq 1 $N); do
    [ -f part$p.sm ] || $SM index part$p.fa part$p.sm
    if [ $p = 1 ]; then in=r$m.fq.gz; else in=left$m.fq; fi
    opt=; [ $p = 1 ] && opt=clean
    $SM map -t $T -v 3 part$p.sm $in | ./sam_unmapped $opt > next$m.fq
    mv next$m.fq left$m.fq; date
  done
done
awk 'NR%4==1{$0=$0"/1x"}1' left1.fq > hard.fq; awk 'NR%4==1{$0=$0"/2x"}1' left2.fq >> hard.fq
echo "difficult reads: $(($(wc -l < hard.fq) / 4))"
for p in $(seq 1 $N); do $SM map -t $T -v 10 -x 2 -k 3 -c 1000 part$p.sm hard.fq | awk -F'\t' '!/^@/ && $2!=4' > hard$p.sam; date; done
ln -sf ref.fa calls.tsv.ref
$PY "$H/cluster_calls.py" calls.tsv $(for p in $(seq 1 $N); do echo hard$p.sam; done)
curl -sS -f --retry 20 --retry-all-errors -o wgs.crai $CRAM.crai
$PY "$H/validate_calls.py" calls.tsv ref.fa $CRAM validated.tsv wgs.crai
echo PIPELINE_DONE
