#!/usr/bin/env python3
"""Union bigGenePred BED rows, deduplicating stable transcript records."""

from __future__ import annotations

import argparse
from pathlib import Path


def aggregate(inputs: list[Path], output: Path) -> None:
    records: dict[str, tuple[str, str]] = {}
    for source in inputs:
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
            prior = records.get(transcript_id)
            if prior is not None and prior[0] != gene_id:
                raise ValueError(
                    f"transcript {transcript_id!r} is assigned to conflicting gene IDs "
                    f"{prior[0]!r} and {gene_id!r}"
                )
            if prior is not None and prior[1] != raw:
                raise ValueError(f"transcript {transcript_id!r} has conflicting bigGenePred structures")
            records[transcript_id] = (gene_id, raw)
    rows = [record[1] for record in records.values()]
    rows.sort(key=lambda row: (row.split("\t", 1)[0], int(row.split("\t", 3)[1]), row))
    output.write_text("".join(f"{row}\n" for row in rows), encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", nargs="+", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    aggregate(args.input, args.output)


if __name__ == "__main__":
    main()
