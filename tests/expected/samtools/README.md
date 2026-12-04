# samtools reference outputs

All files here are output of samtools 1.25 (the version nf-core/rnaseq uses), from the
container `community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4`.

`all_flags.flagstat` and `all_flags.stats.sn` are `samtools flagstat` and the `SN` lines of
`samtools stats` for the records `all_flags_sam_lines()` in `tests/integration_test.rs` writes:
all 4096 flag values in three mate placements.

`<name>.stats` are the non-comment lines of `samtools stats` for
`tests/data/samtools_stats/<name>.sam`, which are samtools' own regression inputs
(`test/stat/` in samtools 1.25) for the `stats` changes since 1.22.1: coverage of a spliced read
past the coverage buffer (`20_spliced`), a read longer than every earlier one
(`21_mixed_lengths`), duplicate-flagged supplementary records (`22_dup_supp`) and pairs with
TLEN 0 (`23_isize_zero`).

To regenerate, from `tests/`:

```bash
{ printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n'
  awk 'BEGIN{for(f=0;f<4096;f++){printf "f%da\t%d\tchr1\t10\t60\t4M\t=\t10\t0\tACGT\tIIII\n",f,f; printf "f%db\t%d\tchr1\t10\t60\t4M\tchr2\t10\t0\tACGT\tIIII\n",f,f}; for(f=0;f<4096;f++) printf "f%dc\t%d\tchr2\t10\t3\t4M\tchr1\t10\t0\tACGT\tIIII\n",f,f}'
} > all_flags.sam
samtools flagstat all_flags.sam > expected/samtools/all_flags.flagstat
samtools stats all_flags.sam | grep '^SN' > expected/samtools/all_flags.stats.sn
for f in data/samtools_stats/*.sam; do
    samtools stats "$f" | grep -v '^#' > "expected/samtools/$(basename "$f" .sam).stats"
done
```

Do not edit these files by hand.
