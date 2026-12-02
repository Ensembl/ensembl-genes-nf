# RiboSeq Pipeline

Ribosome profiling pipeline: organism setup, data acquisition/collapsing, QC, STAR alignment (genome+transcriptome), RiboMetric + RiboWaltz, BEDGraph/BigWig, optional TrackHub, and optional TranslonScorer scoring.

The final indexed STAR genome and transcriptome BAMs are published under
`star_align/<genome|transcriptome>/<sample>/` for downstream workflows such as
`pipelines/translon-analysis`.

The default getRPF runtime is **0.6.1**, pinned to the verified release digest
`sha256:8717235daa5e232e30cacaa1cae0938c471c0b24ecb1fd6882ed5743898ad76f`.
The image corresponds to release commit `2f90fb92d6042ac561b02e34608914288577afbb`.
No `--getrpf_container` override is needed to select this release.

When investigating samples withheld by getRPF, enable the opt-in diagnostic
branch with `--align_getrpf_holds true`. It exports the original raw reads for
held samples and aligns them with STAR in `Local` mode so end soft clips can be
inspected. These BAMs are published separately under
`star_align/getrpf_holds/<genome|transcriptome>/<sample>/` and are not connected
to production QC, RiboMetric, or downstream analysis.

```bash
nextflow run pipelines/riboseq/main.nf \
  -profile slurm \
  --sample_sheet "$MANIFEST" \
  --star_index "$STAR_INDEX" \
  --gtf "$GTF" \
  --fasta "$FASTA" \
  --chrom_sizes_file "$CHROM_SIZES" \
  --fetch true \
  --rpf_extraction_method getrpf \
  --align_getrpf_holds true \
  --outdir "$OUT"
```

The regular production alignment now passes `--alignEndsType EndToEnd` when
`alignment_type` is `EndToEnd`; the diagnostic hold branch always passes
`--alignEndsType Local` deliberately.

## Storage-bounded production and reruns

The riboseq configuration pins `nf-boost` and enables cleanup of task work
files after downstream consumers finish. Published outputs use copy mode and
remain in `--outdir`. Automatic cleanup means Nextflow `-resume` is not
supported; use the published collapsed alignment inputs for downstream-only
reruns, or fetch the raw reads again when changing adapter/UMI decisions.

The pipeline publishes extraction reports and structure evidence under
`<outdir>/getRPF/extract/`, and publishes the exact STAR input once as a
compressed FASTA under `<outdir>/star_align/input/`. It intentionally does not
publish a second uncompressed copy of each extraction FASTA.

For a downstream-only rerun, point `--collapsed_read_path` at the previous
run's `star_align/input` directory and set `--fetch false`. For a trim-change
rerun, use the original sample sheet and recipe sidecar with `--fetch true
--force_fetch true`; this reacquires and checksum-verifies the exact ENA FASTQs
before applying the updated recipe. Use a new `--outdir` and `-work-dir` for
each attempt so outputs from different trim decisions remain distinguishable.

## Quick Start

```bash
nextflow run main.nf -stub --outdir results
```

For RDP-backed production inputs, see the [release export and control run instructions](species_run_setup/README.md).

## Reusing an existing run context

For a rerun, generate a small config from the reference bundle, sample sheet,
and existing collapsed-read directory. This validates the paths and records
the resolved inputs in `pipeline_info/run_context.json`; processing choices
remain explicit command-line options.

If the reference directory contains the generated `params.config`, it is read
automatically. Otherwise the script discovers the reference files below the
directory. A generic species parameter file containing only settings such as
`base` and `genome_version` is not a reference bundle and will be rejected;
point `--reference-config` at the generated config or use the directory that
contains the actual organism-setup outputs.

```bash
python3 pipelines/riboseq/bin/make_riboseq_run_config.py \
  --reference-dir "$REF" \
  --collapsed-read-path "$OLD_COLLAPSED" \
  --sample-sheet "$MANIFEST" \
  --outdir "$OUT" \
  --output "$OUT/pipeline_info/run_context.config"

nextflow run pipelines/riboseq/main.nf \
  -profile slurm \
  -work-dir "$WORK" \
  -c "$OUT/pipeline_info/run_context.config" \
  --fetch true \
  --force_fetch true \
  --rpf_extraction_method getrpf \
  --getrpf_command extract \
  --run_matrix_mode false
```

The input-resolution table is published under
`$OUT/pipeline_info/input_resolution/`. Since automatic work cleanup is
enabled, do not rely on `-resume`; start a new attempt from durable published
inputs or reacquire raw reads as described above.

## Reusing organism setup outputs

When `--run_organism_setup` is used, the pipeline publishes the generated
reference configuration at:

```bash
$OUT/pipeline_info/riboseq_params.config
```

Use that file as the `-c` input for later processing runs. It contains the
absolute paths to the organism setup outputs; processing-specific inputs such
as `--sample_sheet`, `--collapsed_read_path`, `--outdir`, and `--fetch` should
still be supplied for each run.

```bash
nextflow run pipelines/riboseq/main.nf \
  -profile slurm \
  -work-dir "$WORK" \
  -c "$OUT/pipeline_info/riboseq_params.config" \
  --sample_sheet "$MANIFEST" \
  --collapsed_read_path "$OLD_COLLAPSED" \
  --fetch false \
  --run_matrix_mode false \
  --outdir "$OUT"
```

## Structure

```
.
├── main.nf                       # Subworkflow example (2 tools)
├── workflows/
│   ├── simple_workflow.nf       # Simplest: 1 process only
│   └── subworkflow_example.nf   # Same as main.nf (for reference)
├── subworkflows/                 # 2 reusable subworkflow examples
├── modules/                      # Pipeline processes (including TranslonScorer)
├── advanced_entrypoints/         # Advanced: Entry point system
└── docs/                         # All documentation
```

## Examples

### Simple Workflow (workflows/simple_workflow.nf)
A single process workflow - demonstrates the basics.

```bash
nextflow run workflows/simple_workflow.nf -stub --outdir results
```

**Output**: standard riboseq artifacts (see below)

### Main Workflow (main.nf)
Two subworkflows chained together (also available as `workflows/subworkflow_example.nf`).

```bash
nextflow run main.nf -stub --outdir results
```

**Output**: alignment, analysis, bedgraphs/bigwigs, optional trackhub and translonscorer outputs

### Advanced Entry Points (advanced_entrypoints/)
Dynamic entry point system with automatic workflow resumption.

```bash
cd advanced_entrypoints
nextflow run main.nf --help
nextflow run main.nf -stub --outdir results
```

**Output**: multiple entrypoints for development

## Where to Start

**New to Nextflow?** Start with `workflows/simple_workflow.nf` to understand the basics.

**Familiar with workflows?** Explore `main.nf` to see subworkflow patterns.

**Building complex pipelines?** Check out `advanced_entrypoints/` for the entry point system.

## Documentation

All documentation is in **[docs/](docs/)**:
- [docs/QUICK_START.md](docs/QUICK_START.md) - Complete guide
- [docs/PATTERNS.md](docs/PATTERNS.md) - Common patterns
- [docs/INDEX.md](docs/INDEX.md) - Full index

## Parameters

- `--outdir` - Output directory (default: `'results'`)

### TranslonScorer (optional)

Enable per‑sample scoring after post‑processing for QC‑passing samples:

```bash
nextflow run pipelines/riboseq/main.nf \
  --sample_sheet <samples.csv> \
  --star_index <STAR_index> \
  --gtf <anno.gtf> \
  --fasta <genome.fa> \
  --chrom_sizes_file <chrom.sizes> \
  --run_translonscorer true \
  --translonscorer_bam_type unique_no_junction \
  -profile local -stub
```

Outputs per sample: `<outdir>/translonscorer/<sample>/<sample>_orfs_scored.csv`, `<sample>_report.html`.

### ChOROS sequence-bias correction pilot

ChOROS can be run once per sample after the `good` QC gate. It consumes the
STAR transcriptome BAM and RiboMetric A-site offsets, preserves collapsed-read
abundance through the `ZW` BAM tag, and publishes corrected transcript/codon
counts without replacing the baseline BigWigs.

Build and publish a pinned runtime from
`containers/choros/Dockerfile`, then enable the stage with:

```bash
nextflow run pipelines/riboseq/main.nf \
  --sample_sheet <samples.csv> \
  --star_index <STAR_index> \
  --gtf <annotation.gtf> \
  --fasta <genome.fa> \
  --transcriptome_fasta <transcripts.fa> \
  --ribometric_annotation <ribometric.tsv> \
  --chrom_sizes_file <chrom.sizes> \
  --run_choros true \
  --choros_container <registry>/choros:23d3e424 \
  -profile slurm
```

Organism setup supplies `transcriptome_fasta` and `ribometric_annotation`
automatically. ChOROS requires `ribometric_offset_target = 'a_site'`. Outputs
are written under `<outdir>/choros/<sample>/`; the BAM preparation metrics
report how many query groups survived the conservative single-transcript rule.
