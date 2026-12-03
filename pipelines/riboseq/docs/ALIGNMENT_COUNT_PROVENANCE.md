# Alignment count provenance

Each sample's exact collapsed FASTA supplied to STAR is published at
`star_align/input/<sample>.collapsed.fa.gz`. STAR's indexed genome and
transcriptome BAMs are published under `star_align/genome/<sample>/` and
`star_align/transcriptome/<sample>/`, respectively.

The collapsed FASTA header records the number of biological reads represented
by each distinct sequence (the `COUNT` in the `_xCOUNT` suffix). In the genome
BAM, STAR's `NH` tag records the number of reported alignment loci for each
sequence: `NH=1` identifies a uniquely mapped sequence and `NH>1` a
multimapping sequence. Count each QNAME once, then sum its FASTA multiplicity
within each class; do not sum BAM rows, because a multimapping sequence can
have multiple alignment rows.

The weighted residual `input FASTA multiplicity total - unique - multi`
represents sequences without a reported genome alignment, including sequences
filtered by STAR's multimapping limit. The default BAM omits unmapped records,
so it cannot separate those reasons. STAR's `Log.final.out` retains STAR's
unweighted distinct-sequence summary. Together, the FASTA, genome BAM, and log
support both read-weighted fates and distinct-sequence aligner counts.
