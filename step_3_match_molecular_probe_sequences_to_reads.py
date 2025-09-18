"""
Processes sequencing data to match probe sequences to reads and
generate annotated count tables.

Steps:
1. Load keyfiles: probe sequences, barcodes, sample metadata.
2. Compute reverse complements and prepare full/partial match keys.
3. Process collapsed FASTQ files for each sequencing date.
4. Extract barcodes, probe sequences, and counts from reads.
5. Match reads to probes (full/partial), annotate with metadata.
6. Aggregate matched/unmatched probe counts, output top unmatched.
7. Generate long/wide count tables with probe annotations.

Dependencies:
- pandas
- numpy
- os
"""

import pandas as pd
import numpy as np
import os

# === Directory and file path setup ===
DIR = (
    "/oak/stanford/groups/larsms/Users/kevinroy/scripts_and_keyfiles/"
    "by_project/collaborations/Richard_HYMAN/"
    "20191112_20200804_20221102_combined_analyses"
)
KEYFILES_DIR = os.path.join(DIR, "keyfiles")
COLLAPSED_FASTQ_DIR = os.path.join(DIR, "collapsed_fastq")
COUNTS_TABLE_DIR = os.path.join(DIR, "counts_tables")

PROBE_KEY_FILENAME = os.path.join(KEYFILES_DIR, "human_virus_probes.tsv")
BARCODE_KEY_FILENAME = os.path.join(KEYFILES_DIR, "inline_indexed_primers.tsv")
SAMPLE_KEY_FILENAME = os.path.join(KEYFILES_DIR, "sample_key.tsv")

LONG_FORMAT_FILENAME = os.path.join(
    COUNTS_TABLE_DIR, "combined_counts_table_long_format.tsv"
)
WIDE_FORMAT_FILENAME = os.path.join(
    COUNTS_TABLE_DIR, "combined_counts_table_wide_format.tsv"
)
UNMATCHED_PROBES_FILENAME = os.path.join(
    COUNTS_TABLE_DIR, "unmatched_probes_top_1000.tsv"
)
SAMPLE_SUMMARY_FILENAME = os.path.join(COUNTS_TABLE_DIR, "sample_summary_counts.tsv")

# === Constants for probe extraction ===
FWD_PRIMER = "TACTGAGGTCGGTACACTCT"
SUFFIX_LENGTH = 12
HOMER_SEQ_LENGTH = 60
FWD_PRIMER_SUFFIX = FWD_PRIMER[-SUFFIX_LENGTH:]
REV_PRIMER = "AGTAGCCGTGACTATCGACA"


def rev_comp(seq):
    """Return the reverse complement of a DNA sequence."""
    return seq.translate(
        str.maketrans("ACGTacgtRYMKrymkVBHDvbhdNn ", "TGCAtgcaYRKMyrkmBVDHbvdhNn ")
    )[::-1]


def load_keyfiles():
    """Load probe, barcode, and sample keyfiles as DataFrames."""
    probe_key = pd.read_csv(PROBE_KEY_FILENAME, sep="\t")
    barcode_key = pd.read_csv(BARCODE_KEY_FILENAME, sep="\t")
    sample_key = pd.read_csv(SAMPLE_KEY_FILENAME, sep="\t")
    return probe_key, barcode_key, sample_key


def prepare_probe_keys(probe_key):
    """
    Add reverse complement columns and prepare DataFrames for full and partial probe matching.
    Returns:
        - full_match_key: DataFrame for full sequence match
        - first_20_bp_match_key: DataFrame for first 20 bp match
        - last_20_bp_match_key: DataFrame for last 20 bp match
    """
    probe_key["homer_seq_rc"] = probe_key["HOMER SEQUENCE"].apply(rev_comp).str.upper()
    probe_key["homer_seq_rc_first_20_bp"] = probe_key["homer_seq_rc"].str[:20]
    probe_key["homer_seq_rc_last_20_bp"] = probe_key["homer_seq_rc"].str[-20:]
    full_match_key = probe_key[["homer_seq_rc", "PROBE_ID"]].copy()
    first_20_bp_match_key = probe_key[["homer_seq_rc_first_20_bp", "PROBE_ID"]].copy()
    last_20_bp_match_key = probe_key[["homer_seq_rc_last_20_bp", "PROBE_ID"]].copy()
    return full_match_key, first_20_bp_match_key, last_20_bp_match_key


def prepare_barcode_key(barcode_key):
    """Add combined barcode column for matching."""
    barcode_key["bc_combination"] = (
        barcode_key["R1_inline_bc"] + "+" + barcode_key["R2_inline_bc"]
    )
    return barcode_key


def process_fastq(
    infile,
    sequencing_date,
    full_match_key,
    first_20_bp_match_key,
    last_20_bp_match_key,
    probe_key,
    barcode_key,
):
    """
    Process a collapsed FASTQ file:
    - Extract barcodes, probe sequences, and counts.
    - Match reads to probes (full/partial).
    - Annotate with probe and barcode metadata.
    Returns merged DataFrame.
    """
    # Read collapsed FASTQ (4 lines per record)
    fastq = pd.read_csv(infile, sep="/n", header=None)
    fastq = pd.DataFrame(
        fastq.values.reshape(-1, 4), columns=["read_id", "seq", "+", "qual"]
    )
    fastq["counts"] = fastq["read_id"].str[1:].astype(int)
    fastq["R1_inline_bc"] = fastq["seq"].str[:6]
    fastq["R2_inline_bc"] = fastq["seq"].str[-6:].apply(rev_comp)
    fastq["bc_combination"] = fastq["R1_inline_bc"] + "+" + fastq["R2_inline_bc"]
    fastq["fwd_primer_suffix_idx"] = fastq["seq"].str.find(FWD_PRIMER_SUFFIX)
    # Extract probe sequence (reverse complement) from read
    fastq["homer_seq_rc"] = fastq.apply(
        lambda x: (
            x["seq"][
                x["fwd_primer_suffix_idx"]
                + SUFFIX_LENGTH : x["fwd_primer_suffix_idx"]
                + SUFFIX_LENGTH
                + HOMER_SEQ_LENGTH
            ]
            if x["fwd_primer_suffix_idx"] != -1
            else ""
        ),
        axis=1,
    )
    fastq["homer_seq_rc_first_20_bp"] = fastq["homer_seq_rc"].str[:20]
    fastq["homer_seq_rc_last_20_bp"] = fastq["homer_seq_rc"].str[-20:]

    # === Probe matching ===
    # Full match
    full_match_df = fastq.merge(full_match_key, how="inner", on="homer_seq_rc")
    non_matching = fastq[~fastq["homer_seq_rc"].isin(full_match_df["homer_seq_rc"])]

    # First 20 bp match
    first_20_bp_match_df = non_matching.merge(
        first_20_bp_match_key, how="inner", on="homer_seq_rc_first_20_bp"
    )
    non_matching = non_matching[
        ~non_matching["homer_seq_rc_first_20_bp"].isin(
            first_20_bp_match_df["homer_seq_rc_first_20_bp"]
        )
    ]

    # Last 20 bp match (allow left join to keep unmatched)
    last_20_bp_match_df = non_matching.merge(
        last_20_bp_match_key, how="left", on="homer_seq_rc_last_20_bp"
    )

    # Combine all matched DataFrames
    merged = pd.concat(
        [full_match_df, first_20_bp_match_df, last_20_bp_match_df], axis=0
    )

    # Merge probe and barcode annotations
    probe_key_no_rc = probe_key.drop(
        ["homer_seq_rc", "homer_seq_rc_first_20_bp", "homer_seq_rc_last_20_bp"], axis=1
    )
    merged = merged.merge(probe_key_no_rc, how="left", on="PROBE_ID")
    merged = merged.merge(barcode_key, how="left")
    merged["sequencing_date"] = sequencing_date
    return merged


def main():
    # === Load and prepare keyfiles ===
    probe_key, barcode_key, sample_key = load_keyfiles()
    full_match_key, first_20_bp_match_key, last_20_bp_match_key = prepare_probe_keys(
        probe_key
    )
    barcode_key = prepare_barcode_key(barcode_key)

    # === Process all sequencing dates ===
    combined_df = pd.DataFrame()
    for date in ["20191112", "20200804", "20221102"]:
        infile = os.path.join(COLLAPSED_FASTQ_DIR, f"{date}_collapsed.fastq")
        df = process_fastq(
            infile,
            date,
            full_match_key,
            first_20_bp_match_key,
            last_20_bp_match_key,
            probe_key,
            barcode_key,
        )
        combined_df = pd.concat([combined_df, df], ignore_index=True)

    # === Mark matched/unmatched probes ===
    combined_df["matched"] = combined_df["PROBE_ID"].notna()

    # === Output top unmatched probe sequences ===
    unmatched = combined_df[~combined_df["matched"]]
    unmatched_counts = (
        unmatched.groupby("homer_seq_rc")["counts"]
        .sum()
        .reset_index()
        .sort_values("counts", ascending=False)
    )
    unmatched_counts.head(1000).to_csv(UNMATCHED_PROBES_FILENAME, sep="\t", index=False)

    # === Annotate with sample info and output long format table ===
    combined_df.rename(columns={"primer_mix": "primer_pair"}, inplace=True)
    combined_df["sequencing_date"] = combined_df["sequencing_date"].astype(int)
    merged_df = combined_df.merge(sample_key, how="left")
    merged_df.to_csv(LONG_FORMAT_FILENAME, sep="\t", index=False)

    # === Output wide format table (probe x sample) ===
    pivot = pd.pivot_table(
        merged_df,
        values="counts",
        index="PROBE_ID",
        columns="sample",
        aggfunc=np.sum,
        fill_value=0,
    ).reset_index()
    pivot_annotated = pivot.merge(probe_key, how="left")
    cols_to_write = ["GENUS", "SPECIES", "STRAIN", "POSITION", "TYPE"]
    wide_format = pd.concat(
        [pivot_annotated[cols_to_write], pivot_annotated[pivot.columns]], axis=1
    )
    wide_format.to_csv(WIDE_FORMAT_FILENAME, sep="\t", index=False)

    # === Output sample summary counts ===
    sample_summary = merged_df.groupby("sample")["counts"].sum().reset_index()
    sample_summary.to_csv(SAMPLE_SUMMARY_FILENAME, sep="\t", index=False)

    # === Print summary ===
    print("Processing complete. Output files generated in:", COUNTS_TABLE_DIR)
    print("Long format counts table:", LONG_FORMAT_FILENAME)
    print("Wide format counts table:", WIDE_FORMAT_FILENAME)
    print("Top unmatched probes:", UNMATCHED_PROBES_FILENAME)
    print("Sample summary counts table:", SAMPLE_SUMMARY_FILENAME)


if __name__ == "__main__":
    main()
