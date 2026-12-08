# Gene body pileup fixture

Parity fixture for geneBody_coverage and TIN. Both RSeQC tools count coverage
with pysam's `pileup()` and its defaults. The reads in `gene_body_pileup.bam`
exercise the pileup rules that counting every aligned base gets wrong:

- overlapping proper-pair mates: matching bases (Q30, Q10 and Q6 on both mates),
  mismatching bases (Q20/Q15, Q16/Q16), and overlaps across a deletion and across
  an intron (`N`)
- bases below Q13, and reads without base qualities (`*`)
- orphans (paired without the proper-pair flag), duplicate, QC-fail and
  secondary reads, and a pair with an unmapped mate
- one read name with three records (a supplementary) near the 5' end of
  `G_SPLICED_T1`. The 10M record lies before geneBody's pileup region (which
  starts at the first percentile position) but inside tin.py's (which starts at
  the transcript start), so the overlap is de-duplicated only in geneBody
- 8,100 reads starting at chr1:6301 (`G_DEEP_T1`), over pysam's `max_depth` of
  8,000
- random fragments over every gene, with runs of low-quality bases, small
  indels, spliced reads and sequencing errors in the second mate

`G_EMPTY_T1` has no reads, so every bin of the profile has a transcript without
a pileup column there. That makes `geneBody_coverage.py` print every bin as a
float, as it does on real data.

The GTF has one transcript per gene, so RustQC's representative transcript is
the one in the BED12 file, and both tools profile the same transcripts.

## Files

- `make_fixture.py` writes `gene_body_pileup.sam`, `gene_body_pileup.gtf` and
  `gene_body_pileup.bed` (standard library only, same output on every run).
- `gene_body_pileup.bam` and `.bai` are the SAM sorted and indexed with samtools.
  The SAM is not checked in.
- `tests/expected/rseqc/gene_body_pileup/` holds the outputs of RSeQC 5.0.4
  (pysam 0.24.1) `geneBody_coverage.py` and `tin.py` on the BAM and the BED.

Regenerate everything with `tests/create_gene_body_pileup_test_data.sh` (needs
python3, samtools and RSeQC 5.0.4 on `PATH`). The files here were made with
Python 3.14, samtools 1.24 and RSeQC 5.0.4 with pysam 0.24.1.
