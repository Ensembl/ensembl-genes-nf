# Funannotate CRAM-backed prediction

This pipeline runs one `funannotate predict` analysis per tab-separated
manifest row. The genome and all annotation/evidence files are local files on
the HPS filesystem. Only the RNA-seq CRAMs are downloaded from FTP. The
pipeline stages the inputs, prepares derived evidence, converts CRAMs to BAM,
and runs Funannotate in a container.

The default executor is Slurm. A `local` profile is available for development
and stub checks.

## Workflow

The orchestration is implemented in two subworkflows:
`subworkflows/prepare_funannotate_inputs.nf` prepares the staged inputs and
`subworkflows/run_funannotate_pipeline.nf` passes the prepared tuple to the
Funannotate process.

1. Parse and validate the manifest.
2. Stage the local genome and optional local evidence files.
3. Discover CRAMs from the FTP directory, then download each CRAM as a
   separate Slurm task. Downloads run in parallel up to the configured
   `maxForks` limit and completed files in `stage_dir` are reused. Interrupted
   downloads are kept as `.partial` files and resumed by curl. Each download
   retries all curl failures, including prematurely closed transfers, up to
   ten times.
4. Assemble the local files and downloaded CRAMs into the staged input
   directory, verifying requested SHA-256 checksums where explicit CRAM URLs
   were supplied.
5. Create a genome FASTA index with `samtools faidx`.
6. Check every CRAM with `samtools quickcheck`.
7. Convert each CRAM to BAM using the staged genome as the reference.
8. Merge the converted BAMs, sort the merged BAM, and create its index. The
   main BAM passed to Funannotate is `staged/all_runs.merged.sorted.bam`.
9. Convert all protein-alignment GTFs into one Funannotate GFF3 file.
10. Convert the Scallop GTF to transcript FASTA with `gffread` when present.
11. Run `funannotate predict` using the merged BAM and available evidence.
12. If `--cleanup_stage true` is set, remove the completed assembly's staging
    directory after Funannotate exits successfully.

The original staged inputs are retained. Derived files are added to the staged
directory for the Funannotate task.

## Manifest

The manifest is tab-separated and must contain these columns:

* `cohort_id`
* `assembly_accession`
* `species`
* `genome_path`
* either `cram_ftp_urls` or `cram_ftp_dir`

Optional columns are:

* `cram_sha256s`
* `cram_ftp_dir`
* `transcript_evidence_paths`
* `stringtie_gtf_path`
* `scallop_gtf_path`
* `protein_alignment_paths`
* `trnascan_path`

`cram_ftp_urls` and all `*_paths` lists are semicolon-separated. CRAM URLs may
use either `ftp://` or `https://`. Alternatively, `cram_ftp_dir` may contain a
directory URL; the pipeline then selects files ending in `.cram` and excludes
companion `.crai` files. CRAM checksums
must be in the same order as `cram_ftp_urls` when supplied. Local paths may be
absolute HPS paths or paths relative to the directory from which Nextflow is
launched. A gzip-compressed genome FASTA (`.fa.gz`) is decompressed into the
staging area as `genome.fa` because `samtools faidx` requires an uncompressed
or BGZF-compressed FASTA.

`protein_alignment_paths` may contain multiple local GTF paths, for example:

```text
/hps/.../genblast1.gtf;/hps/.../genblast2.gtf
```

The source basenames are retained in generated alignment IDs. Each input GTF
must contain `transcript` and `exon` records with a `transcript_id` attribute.

## Evidence handling

### StringTie and Scallop

The StringTie GTF is staged as `stringtie.gtf` and passed directly using
`--stringtie`.

The Scallop GTF is staged as `scallop.gtf`. When present, `gffread` uses the
staged genome to create `staged/scallop_transcripts.fa`. This FASTA is passed as
`--transcript_evidence`.

### Protein alignments

Each protein-alignment GTF is staged separately. The script
`bin/convert_protein_alignments.py` reproduces the manual GenBlast conversion
and writes `staged/genblast_protein_alignments.gff3`. That combined GFF3 is
passed using `--protein_alignments`.

### RNA-seq CRAMs

Each FTP CRAM is converted to a BAM with `samtools view -T genome.fa`. The BAMs
are then merged, sorted, and indexed. Funannotate receives one BAM argument:
`staged/all_runs.merged.sorted.bam`. Set `--cpus` to the requested thread
count for CRAM conversion, merging, sorting, and Funannotate.

## Containers

Containers are declared in the individual modules, following the repository's
module convention. Nextflow downloads them through the configured Singularity
runtime; no local absolute image paths are required.

| Process | Container |
|---|---|
| FTP discovery and CRAM downloads | `quay.io/biocontainers/curl:7.80.0` |
| CRAM validation, conversion, and BAM merging | `quay.io/biocontainers/samtools:1.20` |
| Scallop GTF conversion | `docker://getwilds/gffread:0.12.7` |
| Protein-alignment conversion | Repository-standard `python` process container |
| Funannotate prediction | `docker://nextgenusfs/funannotate` |

The local profile disables containers because stub mode does not execute the
real commands.

## Running

### Generating a manifest by lookup

The manifest can be generated from a two-column TSV without manually entering
the local paths or FTP directories:

```text
assembly_accession	species
GCA_000219625.1	Zymoseptoria tritici
```

Run:

```bash
python pipelines/funannotate/bin/create_funannotate_manifest.py \
  --input assemblies.tsv \
  --output funannotate.tsv
```

The generator searches recursively under
`/hps/nobackup/flicek/ensembl/genebuild/lazar` for each GCA directory and
locates the genome and annotation files below it. It also crawls the FTP
project directory to find the matching GCA directory and verifies that its
`alignment/` directory contains CRAM files. Use `--local-root` and
`--ftp-root` to override the defaults. It stops if an accession is missing or
has more than one complete local or FTP match.

### Slurm

Slurm is the default executor. The explicit profile is also available:

```bash
nextflow run pipelines/funannotate/main.nf \
  -profile slurm \
  --input_manifest /path/to/funannotate.tsv \
  --assembly_accession GCA_000219625.1 \
  --stage_dir /hps/nobackup/flicek/ensembl/genebuild/user/funannotate-stage \
  --outdir /path/to/results \
  --cpus 8 \
  --cleanup_stage true \
  -resume
```

`--assembly_accession` selects one row from a multi-assembly manifest. Use it
to process one GCA at a time. `--cleanup_stage true` deletes only
`${stage_dir}/${safe_cohort_id}` after the corresponding Funannotate process
has succeeded; the published Funannotate output is retained. Cleanup is
disabled by default.

The pipeline supplies only the Funannotate arguments listed in the workflow
description: input genome, output directory, species, merged RNA-seq BAM,
StringTie evidence, transcript evidence, protein alignments, tRNAscan, and
CPUs. The Funannotate database is provided by the container.

### Local stub check

The local profile uses the local executor, disables containers, and uses stub
implementations for all processes:

```bash
nextflow run pipelines/funannotate/main.nf \
  -stub-run \
  -profile local \
  --input_manifest pipelines/funannotate/test/data/funannotate_manifest.tsv \
  --stage_dir /tmp/funannotate-stage \
  --outdir /tmp/funannotate-stub
```

## Outputs

Results are published under:

```text
<outdir>/<assembly_accession>/<safe_cohort_id>/
```

The main output is the Funannotate prediction directory, including the
resulting GFF3 annotation and Funannotate logs. Each process produces a
`versions.yml` file for tool-version tracking. FTP inputs and checksums are
retained under the configured `stage_dir` unless `--cleanup_stage true` is
used. The local source files are not modified.
