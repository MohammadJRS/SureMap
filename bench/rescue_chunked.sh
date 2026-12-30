#!/bin/bash
# The read filter and ten-edit mapping of srr099983.sh, in chunks to limit disk use.
# DROP_READS=1 deletes each read file once it is processed.
# rescue_chunked.sh <dir with part*.sm r1.fq.gz r2.fq.gz> <suremap> [reads per chunk]
set -eo pipefail
H=$(cd "$(dirname "$0")" && pwd); cd "$1"; SM=$2; C=${3:-10000000}; T=${THREADS:-8}
N=$(ls part*.sm | wc -l | tr -d ' ')
[ -x sam_unmapped ] || c++ -O2 -o sam_unmapped "$H/sam_unmapped.cpp"
if [ "$4" = chunk ]; then   # internal: filter cur.fq and append to hard_<mate>.fq
  m=$5
  for p in $(seq 1 $N); do
    [ -s cur.fq ] || break
    opt=; [ $p = 1 ] && opt=clean
    $SM map -t $T -v 3 part$p.sm cur.fq 2>> map.log | ./sam_unmapped $opt > next.fq 2>> map.log; mv next.fq cur.fq
  done
  awk -v m=$m 'NR%4==1{$0=$0"/"m"x"}1' cur.fq >> hard_$m.fq
  echo "mate $m: $6 reads, $(($(wc -l < hard_$m.fq) / 4)) difficult, $(date)"
  exit
fi
for m in 1 2; do
  [ -f hard_$m.done ] && continue
  : > hard_$m.fq
  gzip -dc r$m.fq.gz | awk -v L=$((4 * C)) -v run="'$H/rescue_chunked.sh' . '$SM' $C chunk $m " '
    function go() { close("cur.fq"); if (system(run NR / 4)) { bad = 1; exit 1 } }
    { print > "cur.fq" } NR % L == 0 { go() } END { if (!bad && NR % L) go(); exit bad }'
  rm -f cur.fq; touch hard_$m.done
  [ -z "$DROP_READS" ] || rm r$m.fq.gz
done
cat hard_1.fq hard_2.fq > hard.fq; rm hard_1.fq hard_2.fq
for p in $(seq 1 $N); do $SM map -t $T -v 10 -x 2 -k 3 -c 1000 part$p.sm hard.fq 2>> map.log | awk -F'\t' '!/^@/ && $2!=4' > hard$p.sam; echo "part $p $(date)"; done
echo RESCUE_DONE
