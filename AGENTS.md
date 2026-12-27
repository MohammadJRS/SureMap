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
