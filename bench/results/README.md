# SureMap 2 benchmark results

Files referenced by the paper (see `paper/`).

## Speed and simulation benchmarks

- `speed_vs_columba.txt` — median mapping times of SureMap 2 and Columba on the four read
  sets of Table 1 (five runs each), with the per-read agreement counts: every one of the
  750,000 reads either received identical best distances and location sets from both
  tools (`identical`) or was unmappable by both within the budget (`both unmapped`).
- `clusters_76bp.txt`, `clusters_150bp.txt` — SNV recall by number of planted variants per
  100 bp window (Table 3 and the 150 bp comparison), with false call counts and the number
  of reads placed more than 300 bp from their simulated origin.

## Re-examination of the 2017 cluster

- `figure2_check_HG01095.txt` — alignment summary of the 30x whole-genome reads overlapping
  the chr11 window reported in 2017: all map end-to-end at MAPQ 60 with at most two
  mismatches, none supporting the reported substitutions.
- `figure2_mito_HG01095.txt` — the comparison of the 2017 haplotype with the donor's
  mitochondrial control region.

## Genome-wide rescue in SRR099983 (`rescue/`)

- `pipeline_summary.log` — counts at each stage of the rescue pipeline.
- `supp_clusters.tsv` — all 12,327 substitution clusters, one row each:
  cluster_id, chromosome, span, number of substitutions, whether every call confirmed in
  the 30x data, whether depth at the positions is normal (10-60), the panel status of the
  cluster, and total alternative reads in the 30x data.
- `validated.tsv` — the 19,145 substitution calls with their validation outcome
  (confirmed / absent / unclear) and the supporting read counts in ERR3241819.
- `panel.tsv` — the same calls compared with the donor's phased 1000 Genomes genotypes:
  `panel_alt` (the panel reports the alternative allele in this donor), `panel_ref`
  (site present, donor homozygous reference), `not_in_panel`, `no_panel_chr` (chromosome
  not part of the comparison) or `unread` (query incomplete).
- `mb_analysis.txt`, `mbwa_support.minibwa.tsv` — placement of the 6.8 million difficult
  reads by minibwa: global statistics, and the per-position alternative-allele support of
  minibwa (all reads, and mapping quality at least 20) at the validated cluster positions.

Columns of the TSV files are separated by single tabs; positions are 1-based.
- `haplotype_origin.tsv` — for each validated cluster, how many substitutions have a 31-mer of
  the called sequence within 5 kb in GRCh38, anywhere in GRCh38, and in T2T-CHM13
  (`haplotype_origin.py`).
- `t2t_locus.tsv` — whether the called sequence is at the matching locus of T2T-CHM13 or only
  elsewhere (`t2t_locus.py`).
- `panel_haplotypes.tsv` — the same clusters against the donor's phased panel haplotypes,
  SNVs and indels applied (`panel_haplotypes.py`).
- `sv_overlap.txt` — structural variants the donor carries near the clusters (`sv_overlap.py`).
- `chr1_deletion.txt` — evidence that the chr1:36,319,919 cluster is a 90 bp deletion
  (`check_chr1_deletion.py`).
