#!/usr/bin/env python3
"""Validate one paired, doctored genome/transcriptome BAM set."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import pysam

from doctor_ribo_bams import aligned_genome_positions, load_models, load_offsets, psite_tx, ref_alias


def read_tsv(path):
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def qkey(rec):
    return rec.query_name, (rec.get_tag("RG") if rec.has_tag("RG") else "")


def record_signature(rec):
    return (rec.query_name, rec.flag, rec.reference_id, rec.reference_start,
            tuple(rec.cigartuples or ()), rec.query_sequence,
            tuple(rec.query_qualities) if rec.query_qualities is not None else None)


def bam_summary(path):
    records, lengths, has_synthetic = 0, Counter(), False
    with pysam.AlignmentFile(path, "rb") as bam:
        for rec in bam.fetch(until_eof=True):
            records += 1
            lengths[rec.query_length or 0] += 1
            has_synthetic |= rec.query_name.startswith("DOCTOR_")
    return records, lengths, has_synthetic


def digest_add(state, rec):
    d = int.from_bytes(hashlib.sha256(repr(record_signature(rec)).encode()).digest()[:16], "big")
    state[0] = (state[0] + d) % (1 << 128)
    state[1] ^= d
    state[2] += 1


def compare_space(label, baseline, doctored, changed_keys, changed_new_names):
    with pysam.AlignmentFile(baseline, "rb") as old, pysam.AlignmentFile(doctored, "rb") as new:
        old_count, old_lengths = 0, Counter()
        expected_untouched = [0, 0, 0]
        for rec in old.fetch(until_eof=True):
            old_count += 1
            old_lengths[rec.query_length or 0] += 1
            if qkey(rec) not in changed_keys:
                digest_add(expected_untouched, rec)
        new_count, new_lengths = 0, Counter()
        actual_untouched, new_selected = [0, 0, 0], defaultdict(list)
        for rec in new.fetch(until_eof=True):
            new_count += 1
            new_lengths[rec.query_length or 0] += 1
            if rec.query_name in changed_new_names:
                new_selected[rec.query_name].append(rec)
            else:
                digest_add(actual_untouched, rec)
        if old_count != new_count:
            raise ValueError(f"{label}: record count changed {old_count} -> {new_count}")
        if old_lengths != new_lengths:
            raise ValueError(f"{label}: read-length distribution changed")
        if expected_untouched != actual_untouched:
            raise ValueError(f"{label}: one or more unedited alignment records changed")
        for name in changed_new_names:
            recs = new_selected[name]
            if len(recs) != 1 or recs[0].is_unmapped or recs[0].is_secondary or recs[0].is_supplementary:
                raise ValueError(f"{label}: edited read {name} is not one unique primary alignment")
        return {"record_count": new_count, "read_length_counts": dict(sorted(new_lengths.items())),
                "unchanged_alignment_records": actual_untouched[2],
                "edited_alignment_records": len(changed_new_names), "edited_records": new_selected}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--baseline-genome-bam", type=Path, required=True)
    ap.add_argument("--baseline-transcriptome-bam", type=Path, required=True)
    ap.add_argument("--genome-bam", type=Path, required=True)
    ap.add_argument("--transcriptome-bam", type=Path, required=True)
    ap.add_argument("--genome-fasta", type=Path, required=True)
    ap.add_argument("--gtf", type=Path, required=True)
    ap.add_argument("--offsets", type=Path, required=True)
    ap.add_argument("--offset-site", choices=("a_site", "p_site"), required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--changed-reads", type=Path, required=True)
    ap.add_argument("--report", type=Path, required=True)
    args = ap.parse_args()

    edits, changes = read_tsv(args.manifest), read_tsv(args.changed_reads)
    if not changes:
        raise ValueError("No changed reads recorded")
    model_by_id = load_models(args.gtf, {e["transcript_id"] for e in edits})
    offsets = load_offsets(args.offsets)
    for p in (args.baseline_genome_bam, args.baseline_transcriptome_bam,
              args.genome_bam, args.transcriptome_bam):
        subprocess.run(["samtools", "quickcheck", "-v", str(p)], check=True)
        with pysam.AlignmentFile(p, "rb") as bam:
            if not bam.has_index():
                raise ValueError(f"BAM index unavailable: {p}")
            if bam.references:
                bam.fetch(bam.references[0], 0, 1)
    changed_keys = {(r["old_qname"], r["read_group"]) for r in changes}
    names = {r["synthetic_qname"] for r in changes}
    if len(names) != len(changes):
        raise ValueError("Synthetic query names are not unique")
    if bam_summary(args.baseline_genome_bam)[2]:
        raise ValueError("Baseline BAM already contains the reserved synthetic name prefix")
    g = compare_space("genome", args.baseline_genome_bam, args.genome_bam, changed_keys, names)
    t = compare_space("transcriptome", args.baseline_transcriptome_bam,
                      args.transcriptome_bam, changed_keys, names)
    if g["record_count"] != t["record_count"]:
        raise ValueError("Genome/transcriptome alignment record totals differ")

    edit_by_id = {e["edit_id"]: e for e in edits}
    for edit_id, edit in edit_by_id.items():
        group = [r for r in changes if r["edit_id"] == edit_id]
        old = Counter(int(r["old_psite_tx0"]) // 3 for r in group)
        new = Counter(int(r["new_psite_tx0"]) // 3 for r in group)
        if edit["mode"] == "phase_scramble":
            if old != new:
                raise ValueError(f"Phase scramble changed per-codon counts for {edit_id}")
            phase_counts = Counter(int(r["new_frame"]) for r in group)
            if max(phase_counts.values()) - min(phase_counts.values()) > 1:
                raise ValueError(f"Phase scramble is not near-balanced for {edit_id}: {phase_counts}")
        elif edit["mode"] == "move_peak":
            deltas = {int(r["new_psite_tx0"]) - int(r["old_psite_tx0"]) for r in group}
            if len(deltas) != 1 or next(iter(deltas)) % 3:
                raise ValueError(f"Start-peak shift is not a constant in-frame move for {edit_id}")
    transcript_ref_names = set()
    with pysam.AlignmentFile(args.transcriptome_bam, "rb") as tb, \
         pysam.AlignmentFile(args.genome_bam, "rb") as gb, \
         pysam.FastaFile(args.genome_fasta) as fa:
        t_selected = t["edited_records"]
        g_selected = g["edited_records"]
        for row in changes:
            edit = edit_by_id[row["edit_id"]]
            tid = row["transcript_id"]
            model = model_by_id[tid]
            tname = ref_alias(tid, set(tb.references))
            transcript_ref_names.add(tname)
            tr = t_selected[row["synthetic_qname"]][0]
            gr = g_selected[row["synthetic_qname"]][0]
            if tb.get_reference_name(tr.reference_id) != tname:
                raise ValueError(f"Edited transcriptome read left its target transcript: {row['synthetic_qname']}")
            if gr.query_length != tr.query_length or gr.query_sequence != tr.query_sequence:
                raise ValueError(f"Genome/transcriptome sequence or read length differs: {row['synthetic_qname']}")
            tx_start, tx_end = tr.reference_start, tr.reference_end
            if tx_start < 0 or tx_end > len(model["tx_to_genome"]):
                raise ValueError(f"Edited read exceeds transcript bounds: {row['synthetic_qname']}")
            expected = sorted(model["tx_to_genome"][tx_start:tx_end])
            observed = aligned_genome_positions(gr)
            if expected != observed:
                raise ValueError(f"Edited genome/transcriptome exon mapping differs: {row['synthetic_qname']}")
            chrom = ref_alias(model["chrom"], set(gb.references))
            if gb.get_reference_name(gr.reference_id) != chrom:
                raise ValueError(f"Edited read left target chromosome: {row['synthetic_qname']}")
            if gr.is_reverse != (tr.is_reverse ^ (model["strand"] == "-")):
                raise ValueError(f"Edited genome/transcriptome strand differs: {row['synthetic_qname']}")
            if not observed:
                raise ValueError(f"Empty edited genomic alignment: {row['synthetic_qname']}")
            genome_tx_seq = "".join(fa.fetch(chrom, p, p + 1).upper()
                                     for p in model["tx_to_genome"][tx_start:tx_end])
            if model["strand"] == "-":
                genome_tx_seq = genome_tx_seq.translate(str.maketrans("ACGTN", "TGCAN"))
            expected_seq = genome_tx_seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1] if tr.is_reverse else genome_tx_seq
            if tr.query_sequence != expected_seq:
                raise ValueError(f"Edited sequence does not match the genomic reference: {row['synthetic_qname']}")
            off = offsets.get(tr.query_length)
            if off is None:
                raise ValueError(f"Offset missing for read length {tr.query_length}")
            measured = psite_tx(tr, off, args.offset_site)
            if measured != int(row["new_psite_tx0"]):
                raise ValueError(f"Edited P-site does not match design for {row['synthetic_qname']}: {measured}")

    # The source and destination positions stay within the same transcript model.
    # Since all untouched records are byte-semantic matches and edited reads remain
    # on that model, coverage outside the tested transcript locus is invariant.
    report = {
        "status": "PASS", "offset_site": args.offset_site,
        "edited_reads": len(changes), "synthetic_name_prefix": "DOCTOR_",
        "genome": {k: v for k, v in g.items() if k != "edited_records"},
        "transcriptome": {k: v for k, v in t.items() if k != "edited_records"},
        "invariants": {
            "samtools_quickcheck": "PASS", "indexes_open": "PASS",
            "total_alignment_records_unchanged": "PASS",
            "per_read_length_counts_unchanged": "PASS",
            "unedited_alignment_records_identical": "PASS",
            "edited_reads_unique_and_on_target": "PASS",
            "genome_transcriptome_mapping_agrees": "PASS",
            "edited_psites_match_manifest": "PASS",
            "coverage_outside_target_transcript_loci": "PASS by unchanged-record and on-target checks"
        },
        "inputs": {"manifest": str(args.manifest.resolve()),
                   "changed_reads": str(args.changed_reads.resolve()),
                   "gtf": str(args.gtf.resolve()), "offsets": str(args.offsets.resolve())}
    }
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, indent=2) + "\n")
    print(f"PASS: {len(changes)} edits validated; report={args.report}")


if __name__ == "__main__":
    main()
