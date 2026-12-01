# Long-read alignment and de novo StringTie3

This focused pipeline aligns long-read RNA-seq FASTQs to selected genome
assemblies, retains each sorted/indexed BAM, performs de novo StringTie3
assembly per run, merges transcript models per species/assembly, then estimates
abundance for each run against that StringTie-derived merged catalog. It does
not consume external gene annotations.

StringTie performs transcript assembly, merge, and quantification. The workflow
uses separate processes for genome fetching, minimap2 index creation, FASTA
indexing, alignment and BAM sorting, BAM indexing, alignment QC, and each
StringTie operation. Each tool process declares its pinned container directly.
Compute processes retry once with upgraded resources before a failed task is
ignored.

## Run manifest

Provide a tab-delimited file with one row per run:

```tsv
species_id	assembly_id	assembly_accession	run_id	sample_id	technology	fastq	minimap2_preset	nascent_mode
abramis_brama	GCA_963993115.1	GCA_963993115.1	ERR13757885	SAMEA11296570	pacbio	/data/fastq/ERR13757885.fastq.gz	splice:hq	off
```

Required columns are `species_id`, `assembly_id`, `assembly_accession`,
`run_id`, `technology`, and `fastq`. `sample_id`, `minimap2_preset`, and
`nascent_mode` are optional. FASTQ may be a local path (absolute or relative to
the manifest) or an ENA/SRA run URI. Local FASTQs are used directly. Remote
FASTQ URIs mark the run for acquisition; the pipeline uses `run_id` with the
pinned `fastq-dl` tool to resolve and download the accession, preferring ENA
over HTTPS with three attempts and ENA checksum validation. `run_id` must be an
ENA/SRA run accession (`ERR`, `SRR`, or `DRR`) for remote inputs, and exactly
one FASTQ per run is required. The URI is retained in the archived manifest as
provenance. The workflow accepts both GenBank `GCA_...` and RefSeq `GCF_...` assembly
accessions. For GCA, `bin/fetch_genome.py` prefers the latest available Ensembl
Organisms release and falls back to NCBI Datasets. For GCF, it downloads the
exact RefSeq accession from NCBI Datasets, preserving the requested reference
rather than silently substituting its paired GCA assembly. FASTA headers are
normalized before indexing, and the NCBI assembly report is retained beside
the fetched FASTA as provenance. Reference cache directories and FASTA names
retain the original GCA or GCF accession.

A FASTQ column identifies one input file per run. For multiple lanes from one
biological sample, supply one row per run and use `sample_id` as the shared
metadata key; outputs remain per run. `run_id` must be unique across the
manifest. IDs may contain letters, numbers, dots, underscores, and hyphens.
Technology is `ont` or `pacbio`; default minimap2 presets are `splice` and
`splice:hq`, respectively. The supported presets share splice index settings.

All rows for one `species_id` + `assembly_id` must use the same
`assembly_accession` and nascent mode. An assembly gets one genome download and
one minimap2 index, shared by its runs. The FASTA index is built independently.
Alignment depends only on the minimap2 index, so it can start as soon as that
index is ready without waiting for the FASTA index; alignment QC uses the FASTA
index separately. The downloader normalizes reference sequence names before
alignment and transcript assembly.

`nascent_mode` defaults to `off`. For total-RNA / rRNA-depleted libraries,
StringTie3 recommends nascent-aware assembly: set it to `mature` to use `-N`
(emit mature models only), or `retain` to use `--nasc` (also retain nascent
intermediates in the GTF). Keep the value consistent within an assembly so runs
contribute comparable transcript sets to the merge.

## Outputs

```text
pipeline_info/
  input_manifest.tsv
  input_manifest.tsv.sha256
per_assembly/<species>/<assembly accession>/reference/
  reference.fa (or the original accession-named FASTA in legacy entries)
  *_assembly_report.txt (when supplied by NCBI)
  reference.mmi
  reference.fa.fai
  reference_cache.version
per_assembly/<species>/<assembly>/stringtie3/merge/
  merged.gtf
per_run/<species>/<assembly>/<run>/alignment/
  aligned.sorted.bam
  aligned.sorted.bam.csi
  flagstat.txt
  idxstats.tsv
per_run/<species>/<assembly>/<run>/stringtie3/assembly/
  <run_id>.assembled.gtf
  assembly_status.txt (TRANSCRIPTS_FOUND or NO_TRANSCRIPTS)
  gene_abundances.tsv
per_run/<species>/<assembly>/<run>/stringtie3/quantification/
  quantified.gtf
  gene_abundances.tsv
  ballgown/*.ctab
```

The first StringTie pass uses `-L` to assemble long reads de novo and `-A` to
write a gene abundance table. `--merge` combines each assembly's per-run GTFs
without adding external annotation. The second pass uses `-L -e -G` with that
StringTie-generated merged GTF, so every run is quantified against the same
transcript catalog; `-A` and `-b` produce gene abundance and Ballgown coverage
tables. The shared-catalog abundance table is the one to use for cross-run
comparisons. StringTie creates these GTF and evidence tables directly.

An assembly with no `transcript` feature rows is published with
`assembly_status.txt` set to `NO_TRANSCRIPTS`. Such runs retain their BAM and
QC outputs but their empty GTFs are excluded from merge inputs. If every run
for an assembly has no transcript records, the workflow skips that assembly's
merge and quantification rather than failing the other assemblies.

## Batch assembly and final species merge

For multi-wave projects, run each batch with `--defer_merge true`. This keeps
alignment and per-run assembly in the batch phase and avoids creating a partial
species catalog for each wave. After all waves finish, build one merge manifest
from their durable output directories:

```bash
nextflow run pipelines/long-read-stringtie3/main.nf \
  -profile slurm,low_storage \
  --manifest /data/long_reads_wave_001.tsv \
  --defer_merge true \
  --outdir /data/results/release2_wave_001 \
  --reference_cache_dir /data/shared/long-read-reference-cache \
  -work-dir /scratch/nextflow/release2_wave_001

python3 pipelines/long-read-stringtie3/bin/build_stringtie_merge_manifest.py \
  --outdir /data/results/release2_wave_001 \
  --outdir /data/results/release2_wave_002 \
  --output /data/results/release2_final/stringtie_merge_manifest.tsv
```

Repeat `--outdir` for every completed wave. The builder records BAM and GTF
paths, classifies missing or transcript-free assemblies, and rejects duplicate
run outputs. It also supports earlier runs that predate `assembly_status.txt`
by inspecting their published GTFs.

Run the merge-only phase once across the combined manifest:

```bash
nextflow run pipelines/long-read-stringtie3/main.nf \
  -profile slurm,low_storage \
  --run_mode merge \
  --manifest /data/results/release2_final/stringtie_merge_manifest.tsv \
  --outdir /data/results/release2_final \
  --tracedir /data/results/release2_final/pipeline_info \
  -work-dir /scratch/nextflow/release2_final_merge
```

The merge-only phase merges once per species/assembly from all non-empty GTFs
and quantifies every available BAM for that assembly against the resulting
catalog. It does not download FASTQs, align reads, or rebuild references.
`--defer_merge` applies only to batch mode. As with other `low_storage` runs,
do not use `-resume`. The generated merge manifest has columns
`species_id`, `assembly_id`, `assembly_accession`, `run_id`, `sample_id`,
`bam_path`, `gtf_path`, and `assembly_status`; use the builder rather than
hand-editing it.

The retained BAM and CSI are copied to the output directory while a work copy
remains available for downstream tasks and resume. Genome FASTA and indexes are
published together as a versioned reference cache. Complete entries are reused
on later runs, including runs with different FASTQ inputs. By default, the
cache is `<outdir>/per_assembly`; set `--reference_cache_dir` to a stable shared
path to reuse references across result directories. The FASTA, minimap2 index,
FASTA index, and cache-version marker must all be present and nonempty. Existing
published reference bundles without the new marker are also reusable when their
fetch and index version records are all present.

The `low_storage` profile enables `nf-boost` cleanup of intermediate work files
during execution. Published BAMs and the reference cache live outside task work
directories and remain available. Because Boost removes work files needed by
Nextflow `-resume`, do not use `-resume` with this profile. Use it for
production-sized runs only after validating outputs and ignored-task reporting
on a small run. Failed task attempts are retained for their error logs, so
ignored failures can still be investigated. Without `low_storage`, all work
files are retained for resume. Budget scratch for BAMs, published copies,
staged references, and temporary sort files.

## Run

```bash
nextflow run pipelines/long-read-stringtie3/main.nf \
  --manifest /data/long_reads.tsv \
  --outdir /data/long-read-results \
  --reference_cache_dir /data/shared/long-read-reference-cache \
  --tracedir /data/long-read-results/pipeline_info \
  -work-dir /scratch/nextflow/long-read-stringtie3 \
  -profile slurm,low_storage
```

Omit `low_storage` and add `-resume` when continuing a run that must retain
Nextflow's task cache.

The `slurm` profile selects the Slurm executor and Singularity containers. Use
`-profile docker_runtime` for Docker, or `-profile apptainer` where Apptainer
is installed. The shared config writes the report, timeline, and trace into
`tracedir`. The pipeline configuration allows up to 20 concurrent alignments.
Other resource-heavy stages remain capped independently, with one merge at a
time. The executor queue ceiling is configured separately so it does not
throttle the per-process alignment cap; Slurm still schedules jobs according
to cluster availability and policy.

Every genome-download, FASTQ-acquisition, index, alignment, and StringTie task
gets one retry with more CPUs, memory, and/or time; a second failure is ignored
so independent species and runs can finish. The ignored-error limit is unlimited for these
stages. Keep the Nextflow trace: after the run, summarize
the terminal failures (including a short stderr excerpt) with:

```bash
python3 pipelines/long-read-stringtie3/bin/summarize_ignored_failures.py \
  /data/long-read-results/pipeline_info/execution_trace.txt \
  /data/long-read-results/pipeline_info/ignored_failures.tsv
```

For the current five-species mammal pilot, use
`manifests/gdm_mammal_first_test.tsv`. It contains ten runs each from vervet,
rat, dog, cattle, and horse (50 total), ordered within each species as CCS/HiFi
then ONT. One rat run with two FASTQ files was replaced by the next eligible
single-file ONT run because the manifest currently takes one FASTQ URI per run.

For a wiring-only check with the bundled two-species fixture:

```bash
nextflow run pipelines/long-read-stringtie3/main.nf -stub-run -profile test \
  --manifest pipelines/long-read-stringtie3/test/data/multi_species.tsv \
  --outdir /tmp/long-read-stringtie3-test
```

Stub execution checks channel wiring and output layout; use a real, small
container-backed run before production deployment.
