#!/bin/bash
# Prepare an Ubuntu 24.04 x86-64 machine for whole_genome.py: server_setup.sh <work dir>
# Expects this repository around the script and real150.fq already in <work dir>.
set -eo pipefail
R=$(cd "$(dirname "$0")/.." && pwd); mkdir -p "$1/bin" "$1/src"; cd "$1"; W=$PWD; J=$(nproc)
export DEBIAN_FRONTEND=noninteractive
[ -n "$SKIP_APT" ] || { apt-get update -qq; apt-get install -y -qq build-essential cmake git curl zlib1g-dev libbz2-dev samtools python3 util-linux tmux > /dev/null; }
ln -sf "$(command -v samtools)" bin/samtools
clone(){ [ -d "src/$1/.git" ] || git clone -q "$2" "src/$1"; git -C "src/$1" checkout -q "$3"; git -C "src/$1" submodule update -q --init --recursive; echo "$1 $(git -C "src/$1" rev-parse HEAD)" >> versions.txt; }
[ -x bin/suremap ] || { rm -rf src/suremap; mkdir src/suremap; cp -r "$R/Makefile" "$R/src" "$R/third_party" src/suremap/; make -C src/suremap clean > /dev/null 2>&1 || true; find src/suremap -name '*.o' -delete; make -C src/suremap suremap > suremap.build.log 2>&1; cp src/suremap/suremap bin/; }
[ -x bin/columba ] || { clone columba https://github.com/biointec/columba.git c2f17fc; (cd src/columba && bash build_script.sh Vanilla) > columba.build.log 2>&1; cp src/columba/build_Vanilla/columba{,_build} bin/; }
if [ -z "$ONLY_MAIN" ]; then
  [ -x bin/gem-mapper ] || { clone gem3 https://github.com/smarco/gem3-mapper.git master; (cd src/gem3 && ./configure && make) > gem3.build.log 2>&1 && cp src/gem3/bin/gem-* bin/ || echo "GEM3 BUILD FAILED, see gem3.build.log"; }
  [ -x bin/yara_mapper ] || { clone seqan https://github.com/seqan/seqan.git main; (cmake -S src/seqan -B src/yara-build -DSEQAN_BUILD_SYSTEM=APP:yara -DCMAKE_BUILD_TYPE=Release && cmake --build src/yara-build -j "$J") > yara.build.log 2>&1 && cp $(find src/yara-build -type f -name 'yara_*' -perm -u+x) bin/ || echo "YARA BUILD FAILED, see yara.build.log"; }
fi
if [ -z "$SKIP_REF" ] && [ ! -f ref.fa ]; then
  U=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.gz
  for i in $(seq 1 100); do curl -sS -f -C - --speed-limit 1000 --speed-time 60 -o ref.fa.gz "$U" && break; sleep 5; done
  gzip -t ref.fa.gz; gzip -dc ref.fa.gz > ref.tmp; [ "$(stat -c %s ref.tmp)" = 3150409646 ]; mv ref.tmp ref.fa
fi
ls -l bin; echo SETUP_DONE
