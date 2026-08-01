#!/bin/bash
# End-to-end smoke test: build a synthetic genome, index it, align simulated
# reads in every mode, and check the reads land where they were drawn from.
#
#   ./tests/run_tests.sh [path-to-SureMap-Aligner.o]
set -u

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
ALIGNER="${1:-$ROOT/SureMap-Aligner.o}"
WORK="$ROOT/tests/work"
CXX="${CXX:-g++}"

if [ ! -x "$ALIGNER" ]; then
  echo "aligner not found at $ALIGNER -- run 'make aligner' first" >&2
  exit 1
fi

rm -rf "$WORK"
mkdir -p "$WORK"

echo "building test index builder..."
$CXX -I"$ROOT" -I"$ROOT/src" -std=c++11 -O2 -o "$WORK/make_test_index" \
  "$ROOT/tests/make_test_index.cpp" || exit 1

echo "generating synthetic reference and reads..."
python3 "$ROOT/tests/gen_test_data.py" "$WORK" || exit 1
"$WORK/make_test_index" "$WORK/ref.fa" "$WORK/ref.fa" 2>/dev/null || exit 1

status=0
run() {
  local name="$1"; local fq="$2"; local minpct="$3"; local tol="$4"; shift 4
  "$ALIGNER" "$@" -o "$WORK/$name.sam" "$WORK/ref.fa" "$WORK/$fq" >/dev/null 2>&1
  python3 "$ROOT/tests/check_sam.py" "$WORK/$name.sam" "$name" "$minpct" "$tol" || status=1
}

echo "aligning..."
run short_mis   short.fastq       95 2  short -t 1 -v 3 -k 5
run short_gap   short_indel.fastq 85 3  short -t 1 -g -v 3 -k 5
run short_err   short_indel.fastq 95 3  short -t 1 -g -e 0.1 -k 3 -m sensitive
run short_uniq  short.fastq       95 2  short -t 1 -v 3 -u
run short_mt    short_indel.fastq 85 3  short -t 4 -g -v 3 -k 5
run hard_sens   hard.fastq        80 12 hard  -t 1 -v 4 -k 10 -g -m sensitive
run long_frag   long.fastq        90 60 long  -t 1 -L 500

if [ $status -eq 0 ]; then
  echo "all tests passed"
else
  echo "some tests failed" >&2
fi
exit $status
