# Rescue with long-read truth: rules fixed before any result was seen

Donor NA18989. Discovery: SRR112296 (exome, 2x76 bp). Truth: HGSVC3 Verkko assembly
(20230818 batch 1: hap1, hap2, unassigned). Reference: the GRCh38 set used for SRR099983.

1. Filtering, mapping and calling: exactly as `srr099983.sh` and `cluster_calls.py`, thresholds unchanged.
2. bwa-mem maps the same difficult reads to the same reference. The same calling thresholds are
   applied to its primary alignments at MAPQ >= 20; results at MAPQ >= 0 are also reported.
3. Unit of analysis: clusters of two or more substitutions, for each mapper separately.
4. Every 31-mer covering a called substitution (all calls of the cluster applied) is searched in the
   assembly. The matching locus is found from unique flanking 31-mers (`t2t_locus.py`).
   - true: every substitution is covered by a 31-mer at the matching locus
   - misplaced: every substitution is covered, but only away from the locus
   - false: otherwise; clusters whose locus cannot be found are reported separately
5. Clusters that lie within 100 bp of a deletion or insertion in the donor's assembly are counted separately,
   because a sequence at the locus can still be a structural variant written as substitutions.
6. Primary outcome: the number of true clusters found by SureMap 2 and not bwa-mem, and the reverse,
   with the precision of each mapper. It is reported whichever mapper it favours.
7. Limit: only reads that no location matches within three edits are used, so this compares the
   mappers on difficult reads, not as complete variant-calling pipelines.

Data note, added before any read was mapped: the reads come from the 1000 Genomes phase 3 copy
(`SRR112296_{1,2}.filt.fastq.gz`, about 1% smaller than the ENA files) because ENA was too slow. That copy has
the project's own read filter applied; both mappers receive the same reads.
