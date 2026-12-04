# CRAM 3.1 fixture

`test.cram` is `tests/data/test.bam` written as CRAM 3.1 with samtools' default
codecs, which include rANS-Nx16 (`rNx16`) and the name tokeniser (`tok3`):

```sh
samtools view -h -O cram,version=3.1,no_ref=1 -o test.cram ../test.bam
samtools index test.cram
```

Generated with samtools 1.21. `no_ref=1` stores the read sequences in the file,
so `ref.fa` (chr1 and chr2, 20 kb of `N` each) only satisfies RustQC's
`--reference` requirement; it is never used to decode the sequences.
