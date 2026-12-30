# Server experiment plan (whole-genome speed, GEM3, Yara)

Goal: answer the three questions reviewers are most likely to ask.
Estimated cost: $15-40 total. Estimated wall time: 1-2 days including setup.

## Machine

- 64 GB RAM minimum, 128 GB safer (building the SureMap 2 index of GRCh38 is estimated to peak at
  ~41 GB; Columba is unmeasured), 8+ dedicated cores, ~300 GB disk, x86_64.
- Run `server_setup.sh <dir>`, then `whole_genome.py <dir> check index reads speed others`.
  Examples: Hetzner CCX33 (~$0.10/h, 8 vCPU 32 GB), AWS c5.4xlarge spot,
  or a small dedicated box for a day. x86 is required because Columba and
  GEM3 have x86-specific code paths.

## What to run

1. **Whole-genome speed comparison** (the headline gap)
   - Reference: same GRCh38 no-alt + hs38d1 analysis set used in the paper
     (ftp.ncbi.nlm.nih.gov /genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/
       seqs_for_alignment_pipelines.ucsc_ids/
       GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.gz)
   - `./suremap index` on the whole genome, then map the four read sets of
     Table 1 with the same command lines as bench/speed.py uses.
   - Columba 2.0.3 (commit c2f17fc) all-best at 95% identity, same budget,
     five runs each, median of logged mapping times.
   - Report peak RSS of both index build and mapping for both tools.

2. **GEM3** (github.com/smarco/gem3-mapper; builds cleanly on Linux x86)
   - Accuracy on the three simulated sets of Table 2 (same scoring:
     primary alignment within 100 bp of origin).
   - Placement of the 6.8M difficult reads against the complete reference,
     analysed with bench/mbwa_analyze.py exactly like bwa/minibwa/strobealign.
   - Note GEM is heuristic: the interesting output is how much evidence
     survives at the 82 clusters (expect similar degradation).

3. **Yara** (github.com/seqan/seqan apps/yara; needs SeqAn2, cmake)
   - Same accuracy benchmark. Yara is the closest lossless competitor after
     Columba, so its speed relative to SureMap 2 matters most.

## Files to copy up

- the repo (git push first, then clone on the server)
- bench/work/real/hard.fq (1.2 GB) for the placement test
- bench/results/ for the analysis scripts' expectations

## Output to bring back

- speed table rows (whole genome), memory numbers
- gem/yara rows for Tables 2 and 3
- gem_support.tsv / yara equivalents + one paragraph for section 3.5
