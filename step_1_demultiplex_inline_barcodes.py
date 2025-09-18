"""
Demultiplexes paired FASTQ files by searching for specific inline barcodes in the first 40 bases
of each read. Writes only matching read pairs to output FASTQ files.
"""

import os

# Input and output directories
UNDETERMINED_FASTQ_DIR = "/oak/stanford/groups/larsms/Users/kevinroy/raw_data/by_sequencing_run/Undetermined_reads/"
OUTDIR = "/oak/stanford/groups/larsms/Users/kevinroy/raw_data/by_project/Richard_HYMAN/all_reads_fastq/"

# Barcodes to search for in each read
READ1_BARCODE = "AGGTCGGTACA"
READ2_BARCODE = "GTGACTATCGA"

# Input FASTQ file paths
READ1_FASTQ = os.path.join(UNDETERMINED_FASTQ_DIR, "20221021_H202SC22103188_R1.fastq")
READ2_FASTQ = os.path.join(UNDETERMINED_FASTQ_DIR, "20221021_H202SC22103188_R2.fastq")

# Output FASTQ file paths
READ1_OUTFILE = os.path.join(OUTDIR, "20221021_Richard_R1.fastq")
READ2_OUTFILE = os.path.join(OUTDIR, "20221021_Richard_R2.fastq")


def demultiplex_fastq(
    read1_fastq: str,
    read2_fastq: str,
    read1_barcode: str,
    read2_barcode: str,
    read1_outfile: str,
    read2_outfile: str,
) -> None:
    """
    Demultiplex paired FASTQ files by searching for specific inline barcodes.

    Args:
        read1_fastq (str): Path to input Read 1 FASTQ file.
        read2_fastq (str): Path to input Read 2 FASTQ file.
        read1_barcode (str): Barcode sequence to search for in Read 1.
        read2_barcode (str): Barcode sequence to search for in Read 2.
        read1_outfile (str): Path to output Read 1 FASTQ file.
        read2_outfile (str): Path to output Read 2 FASTQ file.
    """
    reads_processed = 0
    barcode_matches = 0

    with open(read1_fastq, "r") as f1, open(read2_fastq, "r") as f2, open(
        read1_outfile, "w"
    ) as out1, open(read2_outfile, "w") as out2:

        while True:
            # Read 4 lines per read (FASTQ format)
            read1_lines = [f1.readline().strip() for _ in range(4)]
            read2_lines = [f2.readline().strip() for _ in range(4)]

            # Check for end of file
            if not read1_lines[0] or not read2_lines[0]:
                break

            reads_processed += 1

            # Check if barcode is present in the first 40 bases of the sequence line
            read1_barcode_match = read1_barcode in read1_lines[1][:40]
            read2_barcode_match = read2_barcode in read2_lines[1][:40]

            if read1_barcode_match and read2_barcode_match:
                barcode_matches += 1
                out1.write("\n".join(read1_lines) + "\n")
                out2.write("\n".join(read2_lines) + "\n")

            # Print progress every 10,000 reads
            if reads_processed % 10000 == 0:
                print(f"Reads processed: {reads_processed}")
                print(f"Barcode matches: {barcode_matches}")

    print(f"Total reads processed: {reads_processed}")
    print(f"Total barcode matches: {barcode_matches}")


if __name__ == "__main__":
    demultiplex_fastq(
        READ1_FASTQ,
        READ2_FASTQ,
        READ1_BARCODE,
        READ2_BARCODE,
        READ1_OUTFILE,
        READ2_OUTFILE,
    )
