#!/usr/bin/env python3
"""
Process BAM files using length-specific offsets from a tab-delimited file
Optimized version using numpy arrays and buffered writes
"""

import argparse
import json
import numpy as np
from pathlib import Path
import logging
from typing import Dict, Iterable, Tuple
import itertools
from itertools import groupby
from operator import itemgetter

# Set up logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)

# Default values for configuration
DEFAULT_CHUNK_SIZE = 100000  # Size of chunks to process at once
DEFAULT_WRITE_BUFFER = 10000  # Number of positions to buffer before writing

# Global variables that can be modified via command line
chunk_size = DEFAULT_CHUNK_SIZE
write_buffer = DEFAULT_WRITE_BUFFER


def cigar_geometry(cigar, reference_start: int, is_reverse: bool):
    """Return aligned query length, read-oriented 5′ clip, and query projection."""
    aligned_length = sum(n for op, n in cigar if op in (0, 1, 7, 8))
    five_prime_cigar = list(reversed(cigar)) if is_reverse else cigar
    five_prime_clip = 0
    for op, n in five_prime_cigar:
        if op in (5, 6):
            continue
        five_prime_clip = n if op == 4 else 0
        break
    coordinates = []
    ref = reference_start
    for op, n in cigar:
        if op in (0, 7, 8):
            coordinates.extend(range(ref, ref + n))
            ref += n
        elif op == 1:
            coordinates.extend([None] * n)
        elif op in (2, 3):
            ref += n
    if is_reverse:
        coordinates.reverse()
    return aligned_length, five_prime_clip, coordinates


def is_profile_eligible(aligned_length: int, five_prime_clip: int) -> bool:
    return five_prime_clip == 0 and 20 <= aligned_length <= 40

def read_offset_file(offset_file: str) -> Dict[int, int]:
    '''Read offset file and return dictionary of read length to offset'''
    offsets = {}
    with open(offset_file) as f:
        next(f)  # Skip header
        for line in f:
            if not line.strip():
                continue
            read_length, offset = line.strip().split('\t')
            offsets[int(read_length)] = int(offset)
    return offsets

class CoverageAccumulator:
    '''Sparse per-strand/per-read-length coverage accumulator.

    The previous implementation allocated one dense chromosome-sized array
    per strand.  Allocating another dense array for every read length would
    make human chromosomes prohibitively expensive, so granular tracks keep
    only the projected positions and multiplicities observed on the current
    chromosome.  The positions are collapsed and sorted immediately before
    they are written.
    '''
    def __init__(self, read_lengths: Iterable[int], stranded: bool = False):
        self.stranded = stranded
        self.read_lengths = tuple(sorted(read_lengths))
        self.strands = ('forward', 'reverse') if stranded else ('combined',)
        keys = [(strand, read_length) for strand in self.strands for read_length in self.read_lengths]
        self.positions = {key: [] for key in keys}
        self.counts = {key: [] for key in keys}
        self.aggregate_positions = {strand: [] for strand in self.strands}
        self.aggregate_counts = {strand: [] for strand in self.strands}

    def add_coverage(
        self,
        position: int,
        count: int,
        is_reverse: bool = False,
        read_length: int = None,
    ):
        '''Add one projected site to its aggregate and length-specific tracks.'''
        strand = 'reverse' if self.stranded and is_reverse else (
            'forward' if self.stranded else 'combined'
        )
        self.aggregate_positions[strand].append(position)
        self.aggregate_counts[strand].append(count)
        if read_length is not None:
            key = (strand, read_length)
            self.positions[key].append(position)
            self.counts[key].append(count)

    def coverage(self, strand: str, read_length: int = None):
        '''Return sorted unique positions and summed counts for one track.'''
        if read_length is None:
            positions = self.aggregate_positions[strand]
            counts = self.aggregate_counts[strand]
        else:
            key = (strand, read_length)
            positions = self.positions[key]
            counts = self.counts[key]
        return collapse_coverage(positions, counts)


def collapse_coverage(positions, counts):
    '''Collapse repeated positions while retaining weighted read counts.'''
    if not positions:
        return np.array([], dtype=np.int64), np.array([], dtype=np.int64)
    positions = np.asarray(positions, dtype=np.int64)
    counts = np.asarray(counts, dtype=np.int64)
    order = np.argsort(positions, kind='mergesort')
    positions = positions[order]
    counts = counts[order]
    starts = np.r_[0, np.flatnonzero(positions[1:] != positions[:-1]) + 1]
    return positions[starts], np.add.reduceat(counts, starts)

def process_reads_chunk(chunk_reads, length_offsets: Dict[int, int], accumulator: CoverageAccumulator, stats=None):
    '''Process a chunk of reads efficiently

    Uses aligned length (number of reference positions) rather than query length
    to properly handle soft-clipped reads from Local alignment mode.
    '''
    # Pre-calculate valid read lengths
    valid_lengths = set(length_offsets.keys())
    stats = stats if stats is not None else {}
    for key in ("mapped_reads", "profile_eligible_reads", "projected_reads", "unprojectable_offsets", "unsupported_offset_lengths"):
        stats.setdefault(key, 0)

    for read in chunk_reads:
        if read.is_unmapped or read.is_secondary or read.is_supplementary or read.cigartuples is None:
            continue
        read_count = int(read.query_name.split("_x")[1]) if "_x" in read.query_name else 1
        stats["mapped_reads"] += read_count
        cigar = read.cigartuples
        aligned_length, five_prime_clip, reference_positions = cigar_geometry(
            cigar, read.reference_start, read.is_reverse
        )
        # Apply the same footprint policy as RiboMetric: aligned query length
        # (including insertions), 20–40 nt, and an aligned 5′ origin.
        if not is_profile_eligible(aligned_length, five_prime_clip):
            continue
        stats["profile_eligible_reads"] += read_count
        if aligned_length not in valid_lengths:
            stats["unsupported_offset_lengths"] += read_count
            continue
        offset = length_offsets[aligned_length]
        if offset < 0 or offset >= aligned_length:
            stats["unprojectable_offsets"] += read_count
            continue

        if offset >= len(reference_positions) or reference_positions[offset] is None:
            stats["unprojectable_offsets"] += read_count
            continue
        asite = reference_positions[offset]

        # Calculate read count
        stats["projected_reads"] += read_count
        accumulator.add_coverage(asite, read_count, read.is_reverse, aligned_length)

def write_coverage_chunk(chrom: str, indices: np.ndarray, values: np.ndarray, outfile: str):
    '''Write sorted non-zero coverage data efficiently.'''
    with open(outfile, 'a') as f:
        for pos, count in zip(indices, values):
            f.write(f"{chrom}\t{pos}\t{pos+1}\t{count}\n")

def output_paths(output_prefix: str, read_lengths: Iterable[int], stranded: bool = False):
    '''Return aggregate and granular bedgraph paths keyed by strand/length.'''
    strands = ('forward', 'reverse') if stranded else ('combined',)
    aggregate = {
        strand: f"{output_prefix}.{strand}.bedgraph" if stranded else f"{output_prefix}.bedgraph"
        for strand in strands
    }
    granular = {
        (strand, read_length): (
            f"{output_prefix}.{strand}.rl{read_length}.bedgraph"
            if stranded else f"{output_prefix}.rl{read_length}.bedgraph"
        )
        for strand in strands
        for read_length in sorted(read_lengths)
    }
    return aggregate, granular


def process_bam_file(filepath: str, length_offsets: Dict[int, int], output_prefix: str, stranded: bool = False):
    '''Process BAM file with optimized data structures and I/O'''
    import pysam

    alignments = pysam.AlignmentFile(filepath, "rb")
    
    read_lengths = sorted(length_offsets)
    aggregate_outfiles, granular_outfiles = output_paths(output_prefix, read_lengths, stranded)

    # Initialize empty files, including lengths with no projected reads, so
    # every requested strand x read-length track has a stable filename.
    for fname in list(aggregate_outfiles.values()) + list(granular_outfiles.values()):
        open(fname, 'w').close()
    
    stats = {}
    # Process each chromosome
    for chrom in alignments.references:
        try:
            # Get chromosome length from header
            chrom_length = alignments.get_reference_length(chrom)
            logger.debug(f"Processing {chrom} (length: {chrom_length})")
            
            # Initialize coverage accumulator
            accumulator = CoverageAccumulator(read_lengths, stranded)
            
            # Process reads in chunks
            reads_iterator = alignments.fetch(chrom)
            while True:
                chunk = list(itertools.islice(reads_iterator, chunk_size))
                if not chunk:
                    break
                process_reads_chunk(chunk, length_offsets, accumulator, stats)
            
            # Write aggregate and granular coverage.  Sorting across all
            # chromosomes is still performed by the Nextflow module.
            for strand in accumulator.strands:
                indices, values = accumulator.coverage(strand)
                write_coverage_chunk(chrom, indices, values, aggregate_outfiles[strand])
                for read_length in read_lengths:
                    indices, values = accumulator.coverage(strand, read_length)
                    write_coverage_chunk(
                        chrom,
                        indices,
                        values,
                        granular_outfiles[(strand, read_length)],
                    )
            
            # Clear memory
            del accumulator
            
        except ValueError as e:
            logger.warning(f"Error processing {chrom}: {e}")
            continue
    alignments.close()
    stats["profile_eligible_fraction"] = (
        stats.get("profile_eligible_reads", 0) / stats.get("mapped_reads", 1)
        if stats.get("mapped_reads", 0) else 0.0
    )
    with open(f"{output_prefix}.projection_stats.json", "w") as handle:
        json.dump(stats, handle, indent=2)
        handle.write("\n")
    return stats

def main():
    parser = argparse.ArgumentParser(description="Process BAM file using length-specific offsets")
    parser.add_argument("-b", "--bam", 
                      required=True,
                      help="Path to the BAM file (with index)")
    parser.add_argument("-o", "--offsets",
                      required=True,
                      help="Tab-delimited file with read length specific offsets")
    parser.add_argument("-p", "--prefix",
                      required=True,
                      type=Path,
                      help="Output file prefix")
    parser.add_argument("--stranded",
                      action="store_true",
                      help="Generate strand-specific output files")
    parser.add_argument("--chunk-size",
                      type=int,
                      default=DEFAULT_CHUNK_SIZE,
                      help="Number of reads to process at once")
    parser.add_argument("--write-buffer",
                      type=int,
                      default=DEFAULT_WRITE_BUFFER,
                      help="Number of positions to buffer before writing")
    parser.add_argument("--debug",
                      action="store_true",
                      help="Enable debug logging")
    
    args = parser.parse_args()
    
    if args.debug:
        logger.setLevel(logging.DEBUG)
        
    # Update global processing parameters if provided
    global chunk_size, write_buffer
    chunk_size = args.chunk_size
    write_buffer = args.write_buffer
    
    # Create output directory if needed
    args.prefix.parent.mkdir(parents=True, exist_ok=True)
    
    try:
        # Read offsets
        logger.info("Reading offsets file")
        length_offsets = read_offset_file(args.offsets)
        logger.info(f"Loaded offsets for {len(length_offsets)} read lengths")
        if not length_offsets:
            raise ValueError(
                f"No usable offsets found in {args.offsets}. "
                "This usually means QC gating found no passing read lengths; "
                "do not send this sample to BEDgraph/BigWig generation."
            )
        
        # Process BAM and write output(s)
        logger.info(f"Processing BAM file {'with' if args.stranded else 'without'} strand separation")
        process_bam_file(args.bam, length_offsets, args.prefix, args.stranded)
        
        logger.info("Processing completed successfully")
        
    except Exception as e:
        logger.error(f"Error processing file: {e}")
        raise

if __name__ == "__main__":
    main()
