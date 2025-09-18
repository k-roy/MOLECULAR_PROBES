import pandas as pd

# Load Agilent probe design file
agilent_probes = pd.read_csv(
    "/Users/kevinroy/Library/CloudStorage/GoogleDrive-kevinroy@stanford.edu/"
    "My Drive/SGTC_genome_editing_group/projects/Richard_Hyman_Virus_Probes/"
    "oligo_sequences_bstonge_08.04.2017_for_internal_use_SS.txt",
    sep="\t",
)

# Load table of identified probes from sequencing data
identified_probes = pd.read_csv(
    "/Users/kevinroy/Library/CloudStorage/GoogleDrive-kevinroy@stanford.edu/"
    "My Drive/sequencing_data/scripts_and_keyfiles/by_project/collaborations/"
    "Richard_HYMAN/20250429_combined_analyses/counts_tables/"
    "20250715_cleaned_table.tsv",
    sep="\t",
)

# Filter for virus probes only
designed_virus_probes = agilent_probes.query("Category == 'Human_Virus_Probe'").copy()

# Extract PROBE_ID from oligoID (removes sequence after space, if present)
designed_virus_probes["PROBE_ID"] = (
    designed_virus_probes["oligoID"].str.split(" ").str[0]
)

# Find probes in identified_probes that are not present in the designed virus probes
missing_probes = identified_probes[
    ~identified_probes["PROBE_ID"].isin(designed_virus_probes["PROBE_ID"])
]

# Print the number of missing probes
print(f"Missing probes: {missing_probes.shape[0]}")
