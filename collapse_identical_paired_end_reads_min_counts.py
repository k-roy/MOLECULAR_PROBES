"""
Collapse identical paired-end reads in two FASTQ files into single representative reads.
Annotate read names with the count of identical reads. Only retain reads that meet
a minimum count threshold.

Usage:
    python collapse_identical_paired_end_reads_min_counts.py <in_R1> <in_R2> <out_R1> <out_R2> <min_counts>
"""

import sys
from collections import defaultdict


def collapse_paired_end_reads(in_R1, in_R2, out_R1, out_R2, min_counts):
    """
    Collapse identical paired-end reads, keeping only those with at least min_counts occurrences.
    Write collapsed reads to output FASTQ files, annotating read names with the count.
    """
    paired_end_counts = defaultdict(int)
    paired_end_quals = {}

    reads_processed = 0
    # Read both FASTQ files in parallel, 4 lines per read
    with open(in_R1, "r") as r1, open(in_R2, "r") as r2:
        while True:
            # Read 4 lines for each read from both files
            r1_lines = [r1.readline().rstrip() for _ in range(4)]
            r2_lines = [r2.readline().rstrip() for _ in range(4)]
            # Check for EOF
            if not r1_lines[0] or not r2_lines[0]:
                break

            R1_seq = r1_lines[1]
            R2_seq = r2_lines[1]
            R1_qual = r1_lines[3]
            R2_qual = r2_lines[3]
            paired_end = (R1_seq, R2_seq)
            paired_end_counts[paired_end] += 1
            # Store the most recent quality scores for this sequence pair
            paired_end_quals[paired_end] = (R1_qual, R2_qual)

            reads_processed += 1
            if reads_processed % 10000 == 0:
                print(f"Reads processed: {reads_processed}")

    print(f"Total reads processed: {reads_processed}")
    print("Sorting paired-end reads by counts...")

    # Sort by count, descending
    sorted_paired = sorted(paired_end_counts.items(), key=lambda x: x[1], reverse=True)

    print("Writing collapsed paired-end reads to output FASTQ files...")
    with open(out_R1, "w") as r1_out, open(out_R2, "w") as r2_out:
        for (R1_seq, R2_seq), count in sorted_paired:
            if count >= min_counts:
                R1_qual, R2_qual = paired_end_quals[(R1_seq, R2_seq)]
                R1_name = f"@{count}_R1"
                R2_name = f"@{count}_R2"
                r1_out.write(f"{R1_name}\n{R1_seq}\n+\n{R1_qual}\n")
                r2_out.write(f"{R2_name}\n{R2_seq}\n+\n{R2_qual}\n")

    print("Done.")


if __name__ == "__main__":
    if len(sys.argv) != 6:
        print(
            "Usage: python collapse_identical_paired_end_reads_min_counts.py <in_R1> <in_R2> <out_R1> <out_R2> <min_counts>"
        )
        sys.exit(1)
    in_R1, in_R2, out_R1, out_R2 = sys.argv[1:5]
    min_counts = int(sys.argv[5])
    print(f"Input files: {in_R1}, {in_R2}")
    print(f"Output files: {out_R1}, {out_R2}")
    print(f"Minimum count threshold: {min_counts}")
    collapse_paired_end_reads(in_R1, in_R2, out_R1, out_R2, min_counts)
