#!/usr/bin/env python3
"""Union bigGenePred BED rows with source-scoped model identifiers.

Run-level de novo gene-model tracks can reuse assembler-local gene and
transcript IDs at unrelated loci.  The source entity therefore forms part of
the aggregate identifier.  Exact duplicate rows from the same source are
collapsed; distinct structures are retained.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import re
from pathlib import Path


def _safe_source_id(source_id: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9_.-]", "_", source_id)
    if not safe:
        raise ValueError(f"source ID {source_id!r} is empty after sanitization")
    return safe


def _default_source_id(source: Path) -> str:
    suffix = ".gene_model.bed"
    return source.name[: -len(suffix)] if source.name.endswith(suffix) else source.stem


def _namespace_fields(fields: list[str], source_id: str, transcript_id: str, gene_id: str) -> tuple[str, str]:
    namespaced_transcript = f"{source_id}__{transcript_id}"
    namespaced_gene = f"{source_id}__{gene_id}"
    for index, value in enumerate(fields):
        if value == transcript_id:
            fields[index] = namespaced_transcript
        elif value == gene_id:
            fields[index] = namespaced_gene
    return namespaced_transcript, namespaced_gene


def aggregate(
    inputs: list[Path],
    output: Path,
    source_ids: list[str] | None = None,
    provenance: Path | None = None,
) -> None:
    if source_ids is None:
        source_ids = [_default_source_id(source) for source in inputs]
    if len(source_ids) != len(inputs):
        raise ValueError(
            f"expected one source ID per input ({len(inputs)} inputs, {len(source_ids)} source IDs)"
        )
    safe_source_ids = [_safe_source_id(source_id) for source_id in source_ids]
    if len(set(safe_source_ids)) != len(safe_source_ids):
        raise ValueError("source IDs collide after sanitization")

    records: dict[str, str] = {}
    transcript_records: dict[str, tuple[str, str]] = {}
    provenance_rows: list[dict[str, str]] = []
    for source, raw_source_id in zip(inputs, safe_source_ids):
        for line_number, raw in enumerate(source.read_text(encoding="utf-8").splitlines(), 1):
            if not raw:
                continue
            fields = raw.split("\t")
            if len(fields) != 20:
                raise ValueError(f"{source}:{line_number}: expected 20 bigGenePred fields, got {len(fields)}")
            transcript_id = fields[3]
            gene_id = fields[12]
            if not transcript_id or not gene_id:
                raise ValueError(f"{source}:{line_number}: stable transcript and gene IDs are required")
            original_raw = raw
            namespaced_transcript, namespaced_gene = _namespace_fields(
                fields, raw_source_id, transcript_id, gene_id
            )
            namespaced_raw = "\t".join(fields)

            # If an individual source contains duplicate assembler IDs with
            # different structures, retain both with deterministic model IDs.
            prior = transcript_records.get(namespaced_transcript)
            if prior is not None and prior[1] != namespaced_raw:
                model_hash = hashlib.sha256(original_raw.encode("utf-8")).hexdigest()[:12]
                collision_transcript = f"{namespaced_transcript}__model_{model_hash}"
                for index, value in enumerate(fields):
                    if value == namespaced_transcript:
                        fields[index] = collision_transcript
                namespaced_transcript = collision_transcript
                namespaced_raw = "\t".join(fields)

            if namespaced_raw in records:
                continue
            records[namespaced_raw] = namespaced_raw
            transcript_records[namespaced_transcript] = (namespaced_gene, namespaced_raw)
            provenance_rows.append(
                {
                    "source_entity_id": raw_source_id,
                    "original_gene_id": gene_id,
                    "original_transcript_id": transcript_id,
                    "aggregate_gene_id": namespaced_gene,
                    "aggregate_transcript_id": namespaced_transcript,
                    "structure_sha256": hashlib.sha256(original_raw.encode("utf-8")).hexdigest(),
                }
            )

    rows = list(records.values())
    rows.sort(key=lambda row: (row.split("\t", 1)[0], int(row.split("\t", 3)[1]), row))
    output.write_text("".join(f"{row}\n" for row in rows), encoding="utf-8")
    if provenance is not None:
        with provenance.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=[
                    "source_entity_id",
                    "original_gene_id",
                    "original_transcript_id",
                    "aggregate_gene_id",
                    "aggregate_transcript_id",
                    "structure_sha256",
                ],
                delimiter="\t",
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(provenance_rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", nargs="+", required=True, type=Path)
    parser.add_argument("--source-id", nargs="+", help="One source entity ID per input file")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--provenance", type=Path)
    args = parser.parse_args()
    aggregate(args.input, args.output, args.source_id, args.provenance)


if __name__ == "__main__":
    main()
