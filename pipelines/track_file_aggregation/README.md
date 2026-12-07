# Track-file aggregation

This DSL2 pipeline is an optional downstream stage for
`pipelines/track_file_preparation`. It consumes the preparation pipeline's
`track_manifest.tsv` plus an explicit aggregation manifest. It never discovers
entities or infers sample/tissue membership from filenames or directories.

The pipeline supports two explicit aggregation modes:

- `raw`: arithmetic sum of source values, with no weighting or scaling;
- `equal_sample`: sum after assigning each contributing sample a weight of
  `1/N`. Coverage values are divided by `N` after merging and junction
  counts are divided by `N` and rounded to integer support for the BigBed schema.

`aggregation_method` is the policy label in the aggregation manifest. Its
operation is product-specific but deterministic:

| Product | `raw` operation | `equal_sample` operation |
|---|---|---|
| Coverage BigWig | `bigWigMerge` sums values from overlapping source intervals at each genomic position; no scaling follows | Sum with `bigWigMerge`, then divide every bedGraph value by the number of contributing samples |
| Splice-junction BigBed | Group by chromosome, start, end and feature strand; sum `unique_reads` and `multi_reads`; require compatible motifs; cap the output display `score` at 1000 | Apply the same grouping and sums, divide both read-count fields by the number of contributing samples, and round half-up to integer counts; cap `score` at 1000 |

For the current pig pilot, `aggregation_method=raw` therefore means:

~~~
coverage: sum of the source run-level coverage values
splice: sum of source unique_reads and multi_reads per junction
weighting: none
scaling: none
rounding: none for coverage; not applicable to raw splice counts
~~~

The word `merge` describes the intermediate UCSC operation used for coverage;
it is not the biological aggregation method. The current aggregation
membership manifest records only `aggregation_method`; the handover
preparation layer must expand that label into the explicit operation, grouping
key, weighting, scaling and rounding policy in machine-readable provenance.

Gene-model BigBeds are aggregated as a union of their bigGenePred records.
Run-level assembler IDs are treated as source-local: the source entity ID is
prepended to every gene/transcript identifier field before the union is made.
Exact duplicate rows from the same source are collapsed, while distinct
structures are retained. The merge writes a tabular provenance sidecar with
the original and aggregate identifiers and a structure checksum. This avoids
incorrectly treating the same Scallop ID from different runs as one model.

## Inputs

The aggregation manifest has one row per source entity and these required
columns:

```text
aggregate_id  aggregate_type  source_entity_id  source_entity_type  aggregation_method
```

Optional columns are `gca_accession`, `aggregate_label`, and `metadata_json`.
`aggregation_method` is `raw` or `equal_sample`; the latter requires
`source_entity_type=sample`. Aggregate types are `sample`, `tissue`, and
`global`. Tissue membership is explicit: callers must assign missing tissue
metadata to an aggregate such as `uncharacterized`; the workflow does not
infer tissue from `organism_part` or other source attributes. One assembly is
required per invocation. Use two invocations for runs-to-samples followed by
samples-to-tissues.

Coverage aggregation operates on existing normalized BigWigs; it does not pool
reads or recalculate coverage from BAMs. The preparation manifest must contain
machine-readable JSON in `normalization_parameters` so incompatible bin sizes
or normalization methods are rejected. Aggregate manifests preserve this
metadata so sample-level outputs can be consumed by a later tissue-level run.
For gene models, the source BigBeds must be bigGenePred; the workflow unions
their rows, verifies stable-ID consistency, and writes an aggregate bigGenePred
BigBed. `--track-types all` includes coverage, splice junctions, and gene models.

## Example

```bash
nextflow run pipelines/track_file_aggregation/main.nf \
  -profile test \
  --track_manifest pipelines/track_file_aggregation/test/track_manifest.tsv \
  --aggregation_manifest pipelines/track_file_aggregation/test/aggregation_manifest.tsv \
  --chrom_sizes pipelines/track_file_aggregation/test/chrom.sizes \
  --outdir /tmp/track-file-aggregation-stub
```

Outputs include `track_manifest.tsv`, `aggregate_status.tsv`,
`exceptions.tsv`, checksums, provenance JSON, and the aggregate track files
under the configured output directory.
