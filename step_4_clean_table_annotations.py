"""
step_4_clean_table_annotations.py

Cleans and standardizes a combined viral probe count table for downstream analysis.
- Merges probe metadata
- Extracts and formats key columns
- Applies virus-specific naming conventions
- Outputs a cleaned table and summary files for inspection
"""

import pandas as pd
import datetime
import os

# --- File paths ---
UPDATED_TABLE_PATH = "/Users/kevinroy/Library/CloudStorage/GoogleDrive-kevinroy@stanford.edu/My Drive/sequencing_data/scripts_and_keyfiles/by_project/collaborations/Richard_HYMAN/20250429_combined_analyses/20191112_20200804_20221102_combined_counts_tables/20250624_updated_table.tsv"
PROBE_ID_KEY_PATH = "/Users/kevinroy/Library/CloudStorage/GoogleDrive-kevinroy@stanford.edu/My Drive/sequencing_data/scripts_and_keyfiles/by_project/collaborations/Richard_HYMAN/20250429_combined_analyses/keyfiles/probe_ID_key.tsv"
SCRIPT_DIR = "/Users/kevinroy/Library/CloudStorage/GoogleDrive-kevinroy@stanford.edu/My Drive/sequencing_data/scripts_and_keyfiles/by_project/collaborations/Richard_HYMAN/20250429_combined_analyses/scripts"
COUNTS_DIR = "/Users/kevinroy/Library/CloudStorage/GoogleDrive-kevinroy@stanford.edu/My Drive/sequencing_data/scripts_and_keyfiles/by_project/collaborations/Richard_HYMAN/20250429_combined_analyses/20191112_20200804_20221102_combined_counts_tables"


def clean_table():
    # --- Load tables ---
    updated_table = pd.read_csv(UPDATED_TABLE_PATH, sep="\t")
    probe_ID_key = pd.read_csv(PROBE_ID_KEY_PATH, sep="\t")

    # --- Merge probe metadata ---
    merged_table = updated_table.merge(probe_ID_key, on="PROBE_ID", how="left")

    # --- Move probe_ID_key columns to the front ---
    columns_to_move = probe_ID_key.columns.tolist()
    new_order = columns_to_move + [
        col for col in merged_table.columns if col not in columns_to_move
    ]
    merged_table = merged_table[new_order]

    # --- Extract NCBI_ACCESSION and PROBE_POSITION from PROBE_ID ---
    split_cols = merged_table["PROBE_ID"].str.split("_", n=2, expand=True)
    merged_table["NCBI_ACCESSION"] = split_cols[0] + "_" + split_cols[1]
    merged_table["PROBE_POSITION"] = split_cols[2]

    # --- Create VIRUS_DESCRIPTION from GENUS, SPECIES, STRAIN ---
    merged_table["VIRUS_DESCRIPTION"] = (
        merged_table["GENUS"].astype(str)
        + " "
        + merged_table["SPECIES"].astype(str)
        + " "
        + merged_table["STRAIN"].astype(str)
    )

    # --- Ensure PROBE_POSITION and POSITION are integers and check equality ---
    merged_table["PROBE_POSITION"] = (
        merged_table["PROBE_POSITION"].fillna(0).astype(int)
    )
    merged_table["POSITION"] = merged_table["POSITION"].fillna(0).astype(int)
    unequal_positions = merged_table[
        merged_table["PROBE_POSITION"] != merged_table["POSITION"]
    ]
    if not unequal_positions.empty:
        print("Warning: PROBE_POSITION and POSITION are not equal for all rows.")
        print(unequal_positions[["PROBE_ID", "PROBE_POSITION", "POSITION"]])

    # --- Reorder columns for output ---
    ordered_columns = [
        "VIRUS_DESCRIPTION",
        "NCBI_ACCESSION",
        "PROBE_POSITION",
        "PROBE_ID",
        "TYPE",
        "BL001",
        "BL003",
        "BL004",
        "BL006",
        "BL008",
        "BL009",
        "BL010",
        "BL012",
        "BL013",
        "BL014",
        "BL020",
        "BL022",
        "BL023",
        "BL026",
        "BL027",
        "BL028",
        "BL030",
        "BL100",
        "BL101",
        "BL103",
        "BL105",
        "BL107",
        "BL110",
        "BL112",
        "NC1",
        "NC2",
        "NC4",
    ]
    merged_table = merged_table[
        [col for col in ordered_columns if col in merged_table.columns]
    ]

    # --- Standardize TYPE column ---
    merged_table["TYPE"] = merged_table["TYPE"].replace(
        {"GP": "Genus-specific probe", "SP": "Species-specific probe"}
    )

    # --- Clean VIRUS_DESCRIPTION entries ---
    merged_table["VIRUS_DESCRIPTION"] = (
        merged_table["VIRUS_DESCRIPTION"]
        .str.replace("complete_genome", "", regex=False)
        .str.strip()
        .str.replace(" 0$", "", regex=True)
        .str.strip()
    )
    merged_table["VIRUS_DESCRIPTION"] = merged_table["VIRUS_DESCRIPTION"].replace(
        {
            "HIV 1": "Human Immunodeficiency Virus 1 (HIV-1)",
            "HIV 2": "Human Immunodeficiency Virus 2 (HIV-2)",
        }
    )

    # --- Herpesvirus naming conventions ---
    merged_table.loc[
        merged_table["NCBI_ACCESSION"].str.contains("NC_001806"), "VIRUS_DESCRIPTION"
    ] = "Human herpesvirus 1"
    merged_table.loc[
        merged_table["NCBI_ACCESSION"].str.contains("NC_001798"), "VIRUS_DESCRIPTION"
    ] = "Human herpesvirus 2"

    # --- Remove underscores from VIRUS_DESCRIPTION ---
    merged_table["VIRUS_DESCRIPTION"] = merged_table["VIRUS_DESCRIPTION"].str.replace(
        "_", " ", regex=False
    )

    # --- Final sort ---
    merged_table.sort_values(
        by=["VIRUS_DESCRIPTION", "NCBI_ACCESSION", "PROBE_POSITION"],
        inplace=True,
        ignore_index=True,
    )

    # --- Print unique TYPE values ---
    print("Unique values in the TYPE column:", merged_table["TYPE"].unique())

    # --- Print and save unique VIRUS_DESCRIPTION entries ---
    unique_virus_descriptions = merged_table["VIRUS_DESCRIPTION"].unique()
    print("Unique VIRUS_DESCRIPTION entries:")
    for description in unique_virus_descriptions:
        print(description)
    with open(
        os.path.join(SCRIPT_DIR, "unique_virus_descriptions_cleaned.txt"), "w"
    ) as f:
        for description in unique_virus_descriptions:
            f.write(description + "\n")

    # --- Identify NCBI_ACCESSIONs with multiple VIRUS_DESCRIPTIONs ---
    with open(os.path.join(SCRIPT_DIR, "multiple_virus_descriptions.txt"), "w") as f:
        for accession in merged_table["NCBI_ACCESSION"].unique():
            entries = merged_table[merged_table["NCBI_ACCESSION"] == accession][
                "VIRUS_DESCRIPTION"
            ].unique()
            if len(entries) > 1:
                for entry in entries:
                    f.write(f"{accession}\t{entry}\n")

    # --- Manual corrections for specific NCBI_ACCESSIONs ---
    accession_changes = {
        "NC_012042": "Bocavirus 2c PK isolate PK 5510",
        "NC_012729": "Human bocavirus 4 NI strain HBoV4 NI 385",
        "NC_001607": "Borna disease virus",
        "NC_005234": "Dobrava virus",
    }
    for accession, description in accession_changes.items():
        merged_table.loc[
            merged_table["NCBI_ACCESSION"] == accession, "VIRUS_DESCRIPTION"
        ] = description

    # --- Final sort before saving ---
    merged_table.sort_values(
        by=["VIRUS_DESCRIPTION", "NCBI_ACCESSION", "PROBE_POSITION"],
        inplace=True,
        ignore_index=True,
    )

    # --- Save cleaned table ---
    date = datetime.datetime.now().strftime("%Y%m%d")
    output_path = os.path.join(COUNTS_DIR, f"{date}_cleaned_table.tsv")
    merged_table.to_csv(output_path, sep="\t", index=False)
    print(f"Cleaned table saved to: {output_path}")


def main():
    """Main entry point."""
    clean_table()


if __name__ == "__main__":
    main()
