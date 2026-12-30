# SureMap project notes

## Build and test
- Build: `make` (produces `suremap`)
- Test: `make test` — runs original short/hard/long smoke tests plus SureMap 2 tests
- Brute-force correctness: `tests/exact_brute_force.py` compares the exact engine against exhaustive DP on a small synthetic genome
- Paper: `cd paper && pdflatex suremap2.tex && bibtex suremap2 && pdflatex suremap2.tex && pdflatex suremap2.tex`

## Layout
- `src/exact/` — SureMap 2 engine (mapper.cpp, extend.h, index.cpp, packed.h); suffix-array + k-mer table, NOT the original FM-index
- `bench/` — all benchmarking scripts; `bench/results` has raw numbers; `bench/work` is large and gitignored
- `bench/srr099983.sh` — real-data pipeline (SRR099983 rescue + validation); parts: split_ref.py, sam_unmapped, cluster_calls.py, validate_calls.py, panel_check2.py, mbwa_analyze.py
- Python venv for analysis scripts: `bench/work/venv/bin/python` (has pysam, numpy)

## Hardware constraints (user's Mac)
- 16 GB RAM total — minibwa index MUST be built with `-l` (low-memory GPL algorithm); default libsais path needs ~50 GB for the human genome
- SureMap 2 whole-genome index (~18 GB) does NOT fit; use split-reference (6 parts) approach
- Network is flaky: downloads need resumable curl loops; EBI mirror (ftp.1000genomes.ebi.ac.uk) works when S3 doesn't
- htslib remote .tbi loading fails: download .tbi locally and pass index= to pysam.TabixFile; pysam "Illegal seek" close errors on remote CRAMs are harmless noise

## Reference used
- GCA_000001405.15 GRCh38 no_alt_plus_hs38d1 analysis set (NCBI seqs_for_alignment_pipelines.ucsc_ids)
- Validation data: ERR3241819 = HG01095 30x CRAM (1000G high coverage), same donor as SRR099983
- Phased panel: CCDG_14151 shapeit2-duohmm-phased per-chromosome VCFs under 1000G_2504_high_coverage/working/20201028_3202_phased/

## Liara / server benchmark lessons (Dec 2025 test server)
- Liara cloud: real x86_64 Xeon (E5-2680 v4, AVX2), zero steal time, stable timings — fine for benchmarks
- SSH keys must be SELECTED in the creation form; registering in the key list alone does not install on existing servers
- Use ~/.ssh/liara_suremap (no passphrase); suremap_bench key has a passphrase and fails non-interactively
- gitlab.com is BLOCKED from Iranian servers (403); Columba's submodule external/Big-BWT must be sideloaded: clone it elsewhere, copy over, then `git config submodule.external/Big-BWT.url /path/to/local/copy` before `git submodule update --init --recursive`
- github.com works fine from the server
- server_setup.sh: repo dir and work dir MUST be different (cp collides otherwise)
- Memory pressure on the Mac (heavy swap) kills outbound ssh connections — cap big jobs before remote work

## x86 server benchmark (Dec 2025, completed)
- Hardware: cloud VM, 32 vCPUs Intel Xeon E5-2680 v4 @ 2.40GHz class (1 thread/core), 62 GB RAM, Ubuntu 24.04.1, kernel 6.8, zero steal time
- All raw results archived in bench/work/server_archive/results.jsonl (stages: check/index/speed/agreement/others/accuracy/heur_speed/hugepage_ab)
- Key results: suremap vs columba whole-genome ratio 1.46-4.97x at 1-8 threads, up to ~12x at 32 threads (columba degrades past 8-16 threads); index build 673s/38.1GB vs 1533s/42.5GB
- Exactness agreement: 750k reads, essentially perfect placement identity
- Yara: indexer segfaults in SA construction even with documented 25x disk requirement met (93GB free) — toolchain defect, excluded
- Hugepage experiment (madvise MADV_HUGEPAGE on SA/text): +3% threaded, +12.8% best case single-thread hard workload — not worth adopting/re-benchmarking
- bwa/minimap2 timing rows exist in heur_speed stage for exactness-cost context
