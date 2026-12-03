# Clean RPF directory and matrix build

Status: revised proposal, 12 October 2026. The codon directory was inspected
read-only; no RPFs have been copied or promoted.

## Decision

Keep this simple. The repository is a directory containing **one accepted
collapsed RPF FASTA per run**. A small `rpf_store.py` script gates additions,
removes runs we no longer trust, lists runs for selective reprocessing, and
supplies the matrix input list by traversing that directory. There is no
catalog service, artifact generation scheme, or separate RPF production
pipeline.

Extend the existing `pipelines/riboseq/main.nf` extraction path to call the
gate after getRPF extraction, length filtering, and cleanliness checking. Add
one small **matrix-only entry point** in the same pipeline directory that
reads `clean/` and invokes the existing `UNIQUE_READS_MATRIX` subworkflow.
The matrix entry point must not call download or getRPF. The existing
end-to-end mode remains available for new or selected runs.

## Directory

```text
rpf_store/
  clean/                    RUN.collapsed.fa[.gz] — one active file per run
  qc/                       RUN.json — source, getRPF version, gate result, reason
  review/                   failed or ambiguous candidate files and reports
  removed/                  previously accepted files withdrawn from clean/
  force_rerun.txt            one run accession per line; optional
```

`clean/` is the sole source of matrix columns. The script treats a run as
absent as soon as its file leaves `clean/`. `review/` and `removed/` preserve
evidence for future QC changes, but matrix building never scans them. The
initial import should link existing review candidates rather than moving
their source files. The script refuses a second active file for the same run
or a filename that does not match the requested accession. A source path and
checksum in the small
`qc/RUN.json` sidecar help identify what was accepted; these are not an
independent registry.

Because `/hps/nobackup` had about 574 GiB available and the inspected
nonempty source FASTAs total about 851 GiB before deduplication, initial
imports should use validated symlinks to existing files on codon. The script
records the source checksum when a file is accepted. Before matrix building,
it checks that each link resolves and its size/mtime match the accepted
sidecar; a changed target is rehashed or rejected. A separate `recheck`
can rehash every accepted file when needed. Source output directories must
be retained while linked.

New runs stay in the ordinary pipeline output directory. After validation,
the gate adds an atomic symlink into `clean/`, avoiding another large copy.

## Initial gate

The first gate is intentionally narrow and can be revised in one script.
For the current structured getRPF report, accept only when:

1. `status` is `emitted`, `transform.emit` is true, and getRPF reports no
   unresolved transform reason or warning flag for retained junction bases.
2. `validation.status` is `resolved` and `validation.value` is
   `riboseq_likely`. This is length/structure evidence, not proof of
   biological periodicity.
3. The gated collapsed FASTA is nonempty, parseable, has positive counts, and
   has lengths within the configured RPF interval.
4. The run accession is unique and matches the input and output names.

Older getRPF report formats, missing reports, `riboseq_possible`, warning
flags, and other uncertain cases go to `review/` until specifically checked.
The gate records the `check-cleanliness` report but does **not** require its
overall `Sample Status: CLEAN`. On codon that status appears for only 22 of
1,024 checked human runs and 1 of 237 checked mm39 runs; most are marked
`NEEDS_SEQSPEC` for low-complexity or length-distribution checks. Treating
that broad status as a hard gate would discard otherwise plausible RPFs.
For example, an inspected emitted mm39 run has `riboseq_likely` validation
and no transform warning, yet its cleanliness status is `NEEDS_SEQSPEC`.

Leave failed candidates in `review/` with a specific reason such as
`withheld`, `empty_after_length_gate`, `transform_warning`,
`validation_uncertain`, `missing_report`, or `malformed_fasta`. Do not let an
optional missing Nextflow output silently drop the run from the audit. The
gate needs a row for every requested run. A nonempty FASTA alone is never a
pass. If a later QC rule makes an accepted run questionable, `remove` moves
it out of `clean/` immediately and records the reason in its sidecar.

When `force_rerun.txt` lists a run, the existing file is skipped for reuse
and that run is sent through the current pinned getRPF. A failed rerun must
not silently reinstate an old file. The operator can keep the old file in
`clean/` until deciding to remove it, or remove it first if it is no longer
trusted. No global `--force_fetch` is needed for selective reprocessing.

## Matrix input

The matrix script traverses `clean/`, joins filenames to the ordinary
`Run,study_accession` sample sheet, verifies links/files and sidecars, and
writes a simple two-column-plus-path input list for `UNIQUE_READS_MATRIX`:
`Run`, `study_accession`, `collapsed_fasta`. It fails on duplicate accessions,
missing study IDs, malformed files, or changed linked targets. It reports
requested runs that are absent from `clean/`; those runs are excluded, not
filled with biological zeroes. The matrix output retains a copy of this
input list so its exact run set is known.

## What codon already has

The inspected root is
`/hps/nobackup/flicek/ensembl/genebuild/jackt/riboseq` on
`codon-slurm-login-01`:

| Source | RPF files | Nonempty | Empty |
| --- | ---: | ---: | ---: |
| `human_matrix_6068/getRPF/gated` | 5,645 | 3,648 | 1,997 |
| `mouse_mm39_orfs_20261004/riboseq/getRPF/gated` | 237 | 237 | 0 |
| `phase2_runs/collapsed_fa` | 127 | 127 | 0 |
| `gencode_pilot_pancreas/collapsed_fa` | 30 | 30 | 0 |
| `getRPF-qc/getRPF/gated` | 24 | 8 | 16 |

These provide 4,014 distinct nonempty-run candidates, **not** 4,014 clean
runs. The mm39 extraction reports include 544 withheld runs. Among its 237
emitted reports, 224 have `riboseq_likely` validation and 150 have no
transform warning flag. A preliminary structural filter (without full FASTA
parsing) selects 141 of the 237 emitted mm39 runs. Older reports use
different fields or lack an explicit status; missing evidence goes to
`review/`.

The root-level `rpf_release_1972.samples.tsv` is a useful review list, not
a list to copy blindly: only 1,148 of its 1,972 accessions have a nonempty
gated FASTA in `human_matrix_6068`. The initial import script should walk
the five source directories, match files and reports by accession, and print
accepted/review/missing counts before creating any links.

## Commands to support

The commands below are the intended interface for `rpf_store.py`; the script
does not exist yet. `scan` is read-only unless `--link-passing` is supplied.
`rpf_sources.tsv` gives each source directory its matching sample sheet and
report paths. Matrix and rerun commands use the sample sheet for the intended
organism/cohort.

```bash
cd /hps/nobackup/flicek/ensembl/genebuild/jackt/riboseq
python3 rpf_store.py scan --sources rpf_sources.tsv --store rpf_store
python3 rpf_store.py scan --sources rpf_sources.tsv \
  --store rpf_store --link-passing
python3 rpf_store.py remove SRR123456 --store rpf_store \
  --reason 'QC review: adapter residue'
python3 rpf_store.py recheck --store rpf_store --dry-run
python3 rpf_store.py recheck --store rpf_store --apply
python3 rpf_store.py rerun-list --store rpf_store \
  --sample-sheet human_riboseq.csv --output rerun_runs.txt
python3 rpf_store.py matrix-inputs --store rpf_store \
  --sample-sheet human_riboseq.csv --output matrix_inputs.tsv
nextflow run pipelines/riboseq/build_matrix_from_clean_rpfs.nf \
  --rpf_inputs matrix_inputs.tsv --outdir matrix_from_clean \
  -profile <site-profile>
```

The `rerun-list` command combines missing runs with explicit
`force_rerun.txt`, without scheduling any already accepted run by default.
The Nextflow extraction path should accept the same run list as a filter on
the ordinary sample sheet.

## Acceptance checks for implementation

- A passing candidate appears as exactly one file in `clean/`; a withheld,
  empty, warned, or uncertain candidate never does and has a reason in
  `review/`. A broad `NEEDS_SEQSPEC` status is recorded, not automatically
  treated as a failed candidate.
- `remove RUN` makes the run disappear from the next matrix input list without
  deleting its evidence; `recheck --dry-run` reports what a revised rule would
  remove before `--apply`; `force_rerun.txt` selects only the named run.
- A failed rerun does not overwrite a trusted RPF or restore a removed RPF.
- Building the matrix twice from unchanged `clean/` schedules no download or
  getRPF tasks and uses the same sample set. Broken or changed symlinks fail
  before conversion.
- Nextflow lint/config/schema checks and a small stub run cover the new
  branch and entry point; a bounded real codon pilot checks the gate.
