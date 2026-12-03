#!/usr/bin/env python3
"""Create a paired genome/transcriptome BAM for one controlled local profile edit.

Manifest columns (TSV): edit_id, transcript_id, source_start_tx0, source_end_tx0,
target_start_tx0, mode. Coordinates are 0-based transcript coordinates. Modes are
``phase_scramble`` (redistribute P-sites within each codon, preserving codon
counts) and ``move_peak`` (translate the selected P-site cluster to an equal-width
window at target_start_tx0; the displacement must be divisible by three).

The script deliberately accepts only unique, primary, single-end, ungapped reads
on one transcript. It rewrites both coordinate-space BAMs from the same selected
read identities, reconstructs sequence from the frozen references, and stops on
ambiguous mappings or unsupported alignments rather than guessing.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import random
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import pysam


BAD_TAGS = {"MD", "NM", "AS", "XS", "SA"}
SYNTHETIC_PREFIX = "DOCTOR_"


def rows(path: Path):
    with path.open(newline="") as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def attr(text: str, key: str) -> str | None:
    m = re.search(rf'(?:^|;\s*){re.escape(key)}\s+"([^"]+)"', text)
    return m.group(1) if m else None


def load_models(gtf: Path, wanted: set[str]):
    models: dict[str, dict] = defaultdict(lambda: {"exons": []})
    with gtf.open() as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9 or f[2] != "exon":
                continue
            tid = attr(f[8], "transcript_id")
            if not tid or tid not in wanted:
                continue
            model = models[tid]
            chrom, strand = f[0], f[6]
            if model.get("chrom") not in (None, chrom) or model.get("strand") not in (None, strand):
                raise ValueError(f"Inconsistent GTF model for {tid}")
            model.update(chrom=chrom, strand=strand)
            model["exons"].append((int(f[3]) - 1, int(f[4])))
    for tid, model in models.items():
        exons = sorted(set(model["exons"]))
        if not exons:
            continue
        model["exons"] = exons if model["strand"] == "+" else list(reversed(exons))
        model["tx_to_genome"] = [p for start, end in model["exons"]
                                 for p in (range(start, end) if model["strand"] == "+"
                                           else range(end - 1, start - 1, -1))]
    return models


def load_offsets(path: Path):
    with path.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        fields = reader.fieldnames or []
        length_col = next((x for x in ("read_len", "read_length", "length") if x in fields), None)
        off_col = next((x for x in ("offset", "new_offset", "computed_offset", "min_offset") if x in fields), None)
        if not length_col or not off_col:
            raise ValueError(f"Offset table must expose read length and offset columns: {fields}")
        out = {}
        for row in reader:
            n, off = int(float(row[length_col])), int(float(row[off_col]))
            if n in out and out[n] != off:
                raise ValueError(f"Conflicting offsets for read length {n}")
            out[n] = off
    if not out:
        raise ValueError("Offset table has no usable offsets")
    return out


def ref_alias(name: str, names: set[str]):
    if name in names:
        return name
    base = name.split(".")[0]
    hits = [n for n in names if n.split(".")[0] == base]
    if len(hits) == 1:
        return hits[0]
    raise ValueError(f"Cannot uniquely map reference name {name!r}; candidates={hits[:5]}")


def qkey(rec):
    return rec.query_name, (rec.get_tag("RG") if rec.has_tag("RG") else "")


def psite_tx(rec, offset: int, site: str) -> int:
    # Offset is counted from the aligned 5' end. For an A-site table convert to
    # P-site by moving three nucleotides back along the read's reference strand.
    delta = -3 if site == "a_site" else 0
    if not rec.is_reverse:
        return rec.reference_start + offset + delta
    return rec.reference_end - 1 - offset - delta


def alignment_start(psite: int, offset: int, reverse: bool, ref_len: int, site: str):
    delta = -3 if site == "a_site" else 0
    if not reverse:
        return psite - offset - delta
    end = psite + offset + delta + 1
    return end - ref_len


def simple_aln(rec):
    return (not rec.is_unmapped and not rec.is_secondary and not rec.is_supplementary
            and not rec.is_paired and rec.cigartuples is not None
            and all(op in (0, 7, 8) for op, _ in rec.cigartuples)
            and rec.query_length == rec.reference_length)


def cigar_from_genome_positions(pos):
    if not pos:
        raise ValueError("Empty transcript-to-genome interval")
    ordered = sorted(pos)
    if len(set(ordered)) != len(ordered):
        raise ValueError("Transcript mapping contains duplicate genomic positions")
    blocks = []
    start = prev = ordered[0]
    for p in ordered[1:]:
        if p == prev + 1:
            prev = p
        else:
            blocks.append((start, prev + 1))
            start = prev = p
    blocks.append((start, prev + 1))
    cigar = []
    for i, (a, b) in enumerate(blocks):
        cigar.append((0, b - a))
        if i + 1 < len(blocks):
            cigar.append((3, blocks[i + 1][0] - b))
    return ordered[0], cigar


def aligned_genome_positions(rec):
    return [p for start, end in rec.get_blocks() for p in range(start, end)]


def revcomp(seq: str):
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def clone_at(rec, ref_id, start, cigar, reverse, name, sequence):
    out = pysam.AlignedSegment(rec.header)
    out.query_name = name
    out.flag = rec.flag
    out.reference_id = ref_id
    out.reference_start = start
    out.mapping_quality = rec.mapping_quality
    out.cigartuples = cigar
    out.next_reference_id = -1
    out.next_reference_start = -1
    out.template_length = 0
    out.query_sequence = sequence
    if rec.query_qualities is not None:
        out.query_qualities = rec.query_qualities
    out.flag = (out.flag | 16) if reverse else (out.flag & ~16)
    for tag, value, typ in rec.get_tags(with_value_type=True):
        if tag not in BAD_TAGS:
            out.set_tag(tag, value, value_type=typ)
    return out


def hash_name(key):
    raw = (key[0] + "\0" + key[1]).encode()
    return hashlib.sha1(raw).hexdigest()[:18]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome-bam", type=Path, required=True)
    ap.add_argument("--transcriptome-bam", type=Path, required=True)
    ap.add_argument("--genome-fasta", type=Path, required=True)
    ap.add_argument("--transcriptome-fasta", type=Path, required=True)
    ap.add_argument("--gtf", type=Path, required=True)
    ap.add_argument("--offsets", type=Path, required=True)
    ap.add_argument("--offset-site", choices=("a_site", "p_site"), required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--outdir", type=Path, required=True)
    args = ap.parse_args()

    edits = list(rows(args.manifest))
    if not edits:
        raise ValueError("Edit manifest is empty")
    models = load_models(args.gtf, {e["transcript_id"] for e in edits})
    offsets = load_offsets(args.offsets)
    edits.sort(key=lambda r: (r["transcript_id"], int(r["source_start_tx0"])))
    seen_intervals = defaultdict(list)
    plans, audit = {}, []
    rng = random.Random(args.seed)
    with pysam.AlignmentFile(args.genome_bam, "rb") as gb, \
         pysam.AlignmentFile(args.transcriptome_bam, "rb") as tb, \
         pysam.FastaFile(args.genome_fasta) as gf, \
         pysam.FastaFile(args.transcriptome_fasta) as tf:
        g_names, t_names = set(gb.references), set(tb.references)
        gtid = {tid: ref_alias(tid, t_names) for tid in {e["transcript_id"] for e in edits}}
        for edit in edits:
            tid, edit_id = edit["transcript_id"], edit["edit_id"]
            if tid not in models:
                raise ValueError(f"Transcript absent from GTF: {tid}")
            model = models[tid]
            txname = gtid[tid]
            s, e = int(edit["source_start_tx0"]), int(edit["source_end_tx0"])
            target = int(edit.get("target_start_tx0") or 0)
            mode = edit["mode"]
            if mode not in ("phase_scramble", "move_peak") or not 0 <= s < e <= len(model["tx_to_genome"]):
                raise ValueError(f"Invalid edit interval/mode: {edit}")
            if mode == "move_peak" and ((e - s) <= 0 or (target - s) % 3 != 0):
                raise ValueError(f"move_peak requires a positive window and multiple-of-three displacement: {edit}")
            if mode == "move_peak" and target + (e - s) > len(model["tx_to_genome"]):
                raise ValueError(f"Moved window extends beyond transcript: {edit}")
            for a, b in seen_intervals[tid]:
                if max(a, s) < min(b, e):
                    raise ValueError(f"Overlapping edit intervals on {tid}: {(a,b)} and {(s,e)}")
            seen_intervals[tid].append((s, e))
            records = [r for r in tb.fetch(txname, max(0, s - 100), min(len(model["tx_to_genome"]), e + 100))
                       if simple_aln(r) and r.reference_start < e and r.reference_end > s]
            selected = []
            for rec in records:
                if rec.query_length not in offsets:
                    continue
                p = psite_tx(rec, offsets[rec.query_length], args.offset_site)
                if s <= p < e:
                    selected.append((rec, p))
            if not selected:
                raise ValueError(f"No eligible unique primary reads in source window {edit_id}")
            if len({qkey(r) for r, _ in selected}) != len(selected):
                raise ValueError(f"Duplicate query/RG keys in source window {edit_id}")
            if mode == "phase_scramble":
                bins = defaultdict(list)
                for rec, p in selected:
                    bins[p // 3].append((rec, p))
                targets = {}
                for codon, group in sorted(bins.items()):
                    phases = [0, 1, 2] * ((len(group) + 2) // 3)
                    rng.shuffle(phases)
                    for (rec, p), phase in zip(group, phases):
                        targets[qkey(rec)] = codon * 3 + phase
            else:
                targets = {qkey(rec): target + (p - s) for rec, p in selected}
            for rec, old_p in selected:
                key = qkey(rec)
                if key in plans:
                    raise ValueError(f"Read selected by multiple edit rows: {key}")
                off = offsets[rec.query_length]
                new_p = targets[key]
                new_start = alignment_start(new_p, off, rec.is_reverse, rec.reference_length, args.offset_site)
                if new_start < 0 or new_start + rec.reference_length > len(model["tx_to_genome"]):
                    raise ValueError(f"Edited alignment leaves transcript: {edit_id}/{key}")
                txseq = tf.fetch(txname, new_start, new_start + rec.reference_length).upper()
                seq = revcomp(txseq) if rec.is_reverse else txseq
                if len(seq) != rec.query_length:
                    raise ValueError(f"Read length changed for {key}")
                g_positions = model["tx_to_genome"][new_start:new_start + rec.reference_length]
                chrom_name = ref_alias(model["chrom"], g_names)
                chrom_ref = gb.get_tid(chrom_name)
                gstart, cigar = cigar_from_genome_positions(g_positions)
                gend = max(g_positions) + 1
                if gstart < 0 or gend > gf.get_reference_length(chrom_name):
                    raise ValueError(f"Edited genome alignment leaves chromosome for {key}")
                gplus = "".join(gf.fetch(chrom_name, p, p + 1).upper() for p in sorted(g_positions))
                grev = rec.is_reverse ^ (model["strand"] == "-")
                gseq = revcomp(gplus) if grev else gplus
                if gseq != seq:
                    raise ValueError(f"Genome/transcriptome reference sequences disagree for {key}")
                new_name = f"{SYNTHETIC_PREFIX}{edit_id}_{hash_name(key)}"
                plans[key] = {"edit_id": edit_id, "transcript_id": tid, "txname": txname,
                              "old_tx_start": rec.reference_start,
                              "old_tx_positions": sorted(model["tx_to_genome"][rec.reference_start:rec.reference_end]),
                              "tx_ref_id": tb.get_tid(txname), "tx_start": new_start,
                              "tx_cigar": [(0, rec.reference_length)], "tx_reverse": rec.is_reverse,
                              "genome_ref_id": chrom_ref, "genome_start": gstart,
                              "genome_cigar": cigar, "genome_reverse": grev,
                              "new_name": new_name, "sequence": seq, "old_psite": old_p,
                              "new_psite": new_p, "read_length": rec.query_length,
                              "model": model}
                audit.append({"edit_id": edit_id, "transcript_id": tid, "old_qname": key[0],
                              "read_group": key[1], "synthetic_qname": new_name,
                              "old_psite_tx0": old_p, "new_psite_tx0": new_p,
                              "read_length": rec.query_length, "old_frame": old_p % 3,
                              "new_frame": new_p % 3})

        # Require selected reads to have one alignment record in each coordinate
        # space; multimappers would make paired coordinate rewriting ambiguous.
        found_t = defaultdict(list)
        for rec in tb.fetch(until_eof=True):
            key = qkey(rec)
            if key in plans:
                found_t[key].append(rec)
        for key, recs in found_t.items():
            if len(recs) != 1 or not simple_aln(recs[0]):
                raise ValueError(f"Expected one ungapped transcriptome alignment for {key}; observed {len(recs)}")

        # Find exactly one genome-space primary record for each selected query key.
        found_g = defaultdict(list)
        for rec in gb.fetch(until_eof=True):
            key = qkey(rec)
            if key in plans:
                if rec.is_secondary or rec.is_supplementary or rec.is_unmapped:
                    found_g[key].append(("nonprimary", rec))
                else:
                    found_g[key].append(("primary", rec))
        for key, p in plans.items():
            prim = [r for kind, r in found_g[key] if kind == "primary"]
            if len(prim) != 1 or len(found_g[key]) != 1:
                raise ValueError(f"Expected one unique genome alignment for {key}; observed {len(found_g[key])}")
            old = prim[0]
            chrom = gb.get_reference_name(old.reference_id)
            if chrom != ref_alias(p["model"]["chrom"], g_names):
                raise ValueError(f"Genome/transcriptome loci disagree for {key}")
            if old.is_reverse != p["genome_reverse"]:
                raise ValueError(f"Genome/transcriptome strand mapping disagrees for {key}")
            if aligned_genome_positions(old) != p["old_tx_positions"]:
                raise ValueError(f"Original genome/transcriptome exon mapping disagrees for {key}")

        args.outdir.mkdir(parents=True, exist_ok=False)
        tmp = args.outdir / "tmp"
        tmp.mkdir()
        g_unsorted, t_unsorted = tmp / "genome.unsorted.bam", tmp / "transcriptome.unsorted.bam"
        with pysam.AlignmentFile(args.genome_bam, "rb") as src_g, \
             pysam.AlignmentFile(g_unsorted, "wb", template=src_g) as out_g:
            for rec in src_g.fetch(until_eof=True):
                key = qkey(rec)
                if key not in plans:
                    out_g.write(rec)
                elif not rec.is_secondary and not rec.is_supplementary and not rec.is_unmapped:
                    p = plans[key]
                    out_g.write(clone_at(rec, p["genome_ref_id"], p["genome_start"],
                                         p["genome_cigar"], p["genome_reverse"],
                                         p["new_name"], p["sequence"]))
        with pysam.AlignmentFile(args.transcriptome_bam, "rb") as src_t, \
             pysam.AlignmentFile(t_unsorted, "wb", template=src_t) as out_t:
            for rec in src_t.fetch(until_eof=True):
                key = qkey(rec)
                if key not in plans:
                    out_t.write(rec)
                elif not rec.is_secondary and not rec.is_supplementary and not rec.is_unmapped:
                    p = plans[key]
                    out_t.write(clone_at(rec, p["tx_ref_id"], p["tx_start"],
                                         p["tx_cigar"], p["tx_reverse"],
                                         p["new_name"], p["sequence"]))
        for source, target_name in ((g_unsorted, "genome.doctored.bam"),
                                    (t_unsorted, "transcriptome.doctored.bam")):
            target = args.outdir / target_name
            pysam.sort("-o", str(target), str(source))
            pysam.index(str(target))
            subprocess.run(["samtools", "quickcheck", "-v", str(target)], check=True)
        with (args.outdir / "changed_reads.tsv").open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(audit[0]), delimiter="\t")
            w.writeheader(); w.writerows(audit)
        profile = Counter((r["edit_id"], r["new_psite_tx0"] // 3, r["new_psite_tx0"] % 3) for r in audit)
        with (args.outdir / "edited_psite_profile.tsv").open("w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["edit_id", "codon_tx0", "frame", "reads"])
            for (edit_id, codon, frame), count in sorted(profile.items()):
                w.writerow([edit_id, codon, frame, count])
        (args.outdir / "recipe.json").write_text(json.dumps({
            "schema_version": 1, "seed": args.seed, "offset_site": args.offset_site,
            "genome_bam": str(args.genome_bam.resolve()),
            "transcriptome_bam": str(args.transcriptome_bam.resolve()),
            "offsets": str(args.offsets.resolve()), "gtf": str(args.gtf.resolve()),
            "genome_fasta": str(args.genome_fasta.resolve()),
            "transcriptome_fasta": str(args.transcriptome_fasta.resolve()),
            "edited_read_count": len(plans), "manifest": str(args.manifest.resolve())
        }, indent=2) + "\n")
        shutil.rmtree(tmp)
    print(f"Edited {len(plans)} unique reads; outputs: {args.outdir}")


if __name__ == "__main__":
    main()
