#!/usr/bin/env python3
"""Create a Funannotate manifest from assembly accessions and species names."""

from __future__ import annotations

import argparse
import csv
import re
import sys
import time
from collections import deque
from pathlib import Path
from urllib.parse import unquote, urljoin, urlparse
from urllib.request import Request, urlopen


MANIFEST_FIELDS = [
    "cohort_id",
    "assembly_accession",
    "species",
    "genome_path",
    "cram_ftp_dir",
    "stringtie_gtf_path",
    "scallop_gtf_path",
    "protein_alignment_paths",
    "trnascan_path",
]
ANNOTATION_PATHS = {
    "stringtie_gtf_path": ("stringtie_output", "annotation.gtf"),
    "scallop_gtf_path": ("scallop_output", "annotation.gtf"),
    "trnascan_path": ("trnascan_output", "annotation.gtf"),
}
# FTP projects use more than one CRAM naming convention. Match the file
# extension exactly so companion .crai files are not selected.
CRAM_PATTERN = re.compile(r"\.cram$")
HREF_PATTERN = re.compile(r'''href=["']([^"']+)["']''', re.IGNORECASE)


def local_matches(root: Path, accession: str) -> list[Path]:
    matches = []
    for path in root.rglob("*"):
        if path.is_dir() and path.name == accession:
            matches.append(path)
    return matches


def find_named_file(root: Path, directory: str, filename: str) -> list[Path]:
    return [
        path
        for path in root.rglob(filename)
        if path.is_file() and path.parent.name == directory
    ]


def find_local_inputs(root: Path, accession: str) -> dict[str, Path]:
    candidates = []
    for gca_dir in local_matches(root, accession):
        genomes = list(gca_dir.rglob("*_softmasked_toplevel.fa.gz"))
        stringtie = find_named_file(gca_dir, "stringtie_output", "annotation.gtf")
        scallop = find_named_file(gca_dir, "scallop_output", "annotation.gtf")
        trnascan = find_named_file(gca_dir, "trnascan_output", "annotation.gtf")
        busco = find_named_file(gca_dir, "busco_output", "annotation.gtf")
        genblast = find_named_file(gca_dir, "genblast_output", "annotation.gtf")
        if all((genomes, stringtie, scallop, trnascan, busco, genblast)):
            candidates.append(
                {
                    "genome_path": genomes[0],
                    "stringtie_gtf_path": stringtie[0],
                    "scallop_gtf_path": scallop[0],
                    "trnascan_path": trnascan[0],
                    "protein_alignment_paths": f"{busco[0]};{genblast[0]}",
                }
            )

    if len(candidates) != 1:
        if not candidates:
            raise ValueError(
                f"{accession}: no local GCA directory contains all required inputs under {root}"
            )
        raise ValueError(f"{accession}: multiple complete local input sets found under {root}")
    return candidates[0]


def fetch_listing(url: str, timeout: int, attempts: int = 3) -> list[str]:
    request = Request(url, headers={"User-Agent": "funannotate-manifest-generator/1.0"})
    last_error = None
    for attempt in range(1, attempts + 1):
        try:
            with urlopen(request, timeout=timeout) as response:
                html = response.read().decode("utf-8", errors="replace")
            return [urljoin(url, href) for href in HREF_PATTERN.findall(html)]
        except Exception as exc:
            last_error = exc
            if attempt < attempts:
                time.sleep(2 * attempt)
    raise RuntimeError(f"{url}: {last_error}")


def ftp_alignment_dir(root_url: str, accession: str, timeout: int) -> str:
    root_url = root_url.rstrip("/") + "/"
    queue = deque([root_url])
    visited = set()
    candidates = []

    while queue:
        current = queue.popleft()
        if current in visited:
            continue
        visited.add(current)
        try:
            links = fetch_listing(current, timeout)
        except Exception as exc:
            if current == root_url:
                raise RuntimeError(f"could not read FTP listing {current}: {exc}") from exc
            print(f"WARNING: skipping FTP listing {current}: {exc}", file=sys.stderr)
            continue

        for link in links:
            parsed = urlparse(link)
            if parsed.netloc != urlparse(root_url).netloc or not link.startswith(root_url):
                continue
            path_name = unquote(parsed.path.rstrip("/").split("/")[-1])
            if path_name in ("", ".", ".."):
                continue
            if path_name == accession and link.endswith("/"):
                alignment = urljoin(link, "alignment/")
                try:
                    alignment_links = fetch_listing(alignment, timeout)
                except Exception as exc:
                    print(f"WARNING: skipping FTP alignment listing {alignment}: {exc}", file=sys.stderr)
                    continue
                if any(CRAM_PATTERN.search(unquote(urlparse(item).path)) for item in alignment_links):
                    candidates.append(alignment)
            elif link.endswith("/"):
                queue.append(link)

    if len(candidates) != 1:
        if not candidates:
            raise ValueError(f"{accession}: no FTP alignment directory with CRAMs found under {root_url}")
        raise ValueError(f"{accession}: multiple FTP alignment directories found: {candidates}")
    return candidates[0]


def read_accessions(path: Path) -> list[tuple[str, str]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"assembly_accession", "species"}
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError("Input TSV must contain assembly_accession and species columns")
        records = []
        for row in reader:
            accession = (row.get("assembly_accession") or "").strip()
            species = (row.get("species") or "").strip()
            if accession and species:
                records.append((accession, species))
        if not records:
            raise ValueError("Input TSV contains no accession/species rows")
        return records


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, type=Path, help="TSV with assembly_accession and species")
    parser.add_argument("--output", required=True, type=Path, help="Output Funannotate manifest TSV")
    parser.add_argument(
        "--local-root",
        type=Path,
        default=Path("/hps/nobackup/flicek/ensembl/genebuild/lazar"),
    )
    parser.add_argument(
        "--ftp-root",
        default="https://ftp.ebi.ac.uk/pub/databases/ensembl/projects/fungidb_veupathdb/",
    )
    parser.add_argument("--timeout", type=int, default=60)
    args = parser.parse_args()

    try:
        records = read_accessions(args.input)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=MANIFEST_FIELDS, delimiter="\t", lineterminator="\n")
            writer.writeheader()
            for index, (accession, species) in enumerate(records, 1):
                local = find_local_inputs(args.local_root, accession)
                ftp_dir = ftp_alignment_dir(args.ftp_root, accession, args.timeout)
                writer.writerow(
                    {
                        "cohort_id": f"fun{index}",
                        "assembly_accession": accession,
                        "species": species,
                        **{key: str(value) for key, value in local.items()},
                        "cram_ftp_dir": ftp_dir,
                    }
                )
                print(f"{accession}: local and FTP inputs found", file=sys.stderr)
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
