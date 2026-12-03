#!/usr/bin/env python3
"""Prepare a footprint-only BAM for offset providers and count input populations."""

import argparse
import json

import pysam


def filter_bam(source, target):
    stats = {
        "mapped_reads": 0,
        "unique_mapped_reads": 0,
        "eligible_reads": 0,
        "excluded_5p_clip": 0,
        "excluded_length": 0,
        "excluded_secondary": 0,
        "excluded_invalid_cigar": 0,
    }
    with pysam.AlignmentFile(source, "rb") as inp, pysam.AlignmentFile(
        target, "wb", template=inp
    ) as out:
        for read in inp.fetch(until_eof=True):
            if read.is_unmapped:
                continue
            count = (
                int(read.query_name.rsplit("_x", 1)[1])
                if "_x" in read.query_name
                else 1
            )
            # Secondary/supplementary records describe placements of existing
            # reads, not additional input molecules. Keep them out of the denominator.
            if read.is_secondary or read.is_supplementary:
                stats["excluded_secondary"] += count
                continue
            stats["mapped_reads"] += count
            if read.has_tag("NH") and read.get_tag("NH") == 1:
                stats["unique_mapped_reads"] += count
            if read.cigartuples is None:
                stats["excluded_invalid_cigar"] += count
                continue
            cigar = list(read.cigartuples)
            aligned_length = sum(n for op, n in cigar if op in (0, 1, 7, 8))
            oriented = list(reversed(cigar)) if read.is_reverse else cigar
            clip5 = 0
            for op, n in oriented:
                if op in (5, 6):
                    continue
                clip5 = n if op == 4 else 0
                break
            if clip5:
                stats["excluded_5p_clip"] += count
                continue
            if not 20 <= aligned_length <= 40:
                stats["excluded_length"] += count
                continue
            aligned_sequence = read.query_alignment_sequence
            aligned_qualities = read.query_alignment_qualities
            if aligned_sequence is None or len(aligned_sequence) != aligned_length:
                stats["excluded_length"] += count
                continue
            # Keep the offset provider's query length equal to M/=X/I consumption.
            read.cigartuples = [(5 if op == 4 else op, n) for op, n in cigar]
            read.query_sequence = aligned_sequence
            if aligned_qualities is not None:
                read.query_qualities = aligned_qualities
            out.write(read)
            stats["eligible_reads"] += count
    pysam.index(target)
    stats["eligible_fraction"] = (
        stats["eligible_reads"] / stats["mapped_reads"]
        if stats["mapped_reads"]
        else 0.0
    )
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source")
    parser.add_argument("target")
    parser.add_argument("report")
    args = parser.parse_args()
    stats = filter_bam(args.source, args.target)
    with open(args.report, "w") as handle:
        json.dump(stats, handle, indent=2)
        handle.write("\n")


if __name__ == "__main__":
    main()
