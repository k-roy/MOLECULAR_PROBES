"""
Filters and visualizes cleaned counts table from step 4.
Generates various plots to assess probe performance and sample quality.
"""

import os
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker

# --- Constants ---
BASE_DIR = (
    "/oak/stanford/groups/larsms/Users/kevinroy/scripts_and_keyfiles/"
    "by_project/collaborations/Richard_HYMAN/"
    "20191112_20200804_20221102_combined_analyses"
)
COUNTS_TABLE_PATH = os.path.join(
    BASE_DIR, "counts_tables", "combined_counts_table_long_format.tsv"
)
KEYFILE_PATH = os.path.join(BASE_DIR, "keyfiles", "human_virus_probes.tsv")
PLOTS_DIR = os.path.join(BASE_DIR, "plots")


def load_data():
    """Load counts table and probe key file as DataFrames."""
    counts_df = pd.read_csv(COUNTS_TABLE_PATH, sep="\t")
    probe_key_df = pd.read_csv(KEYFILE_PATH, sep="\t")
    return counts_df, probe_key_df


def preprocess_counts_df(df):
    """
    Add useful columns for downstream analysis:
    - GENUS_SPECIES: concatenation of GENUS and SPECIES
    - sample_type: first two characters of sample name
    - patient_ID: remaining characters of sample name
    - sample_name: sample_type + '_' + patient_ID
    """
    df["GENUS_SPECIES"] = df["GENUS"] + "_" + df["SPECIES"]
    df["sample_type"] = df["sample"].str[:2]
    df["patient_ID"] = df["sample"].str[2:]
    df["sample_name"] = df["sample_type"] + "_" + df["patient_ID"]
    return df


def select_controls(df):
    """Return only negative control (NC) and water (WA) samples."""
    return df.query('sample_type == "NC" or sample_type == "WA"')


def plot_unique_probe_counts(df):
    """
    Plot the number of unique probe IDs detected per GENUS_SPECIES.
    Only uses the provided DataFrame (e.g., negative controls).
    """
    genus_species_df = (
        df.groupby("GENUS_SPECIES")["PROBE_ID"]
        .nunique()
        .sort_values(ascending=False)
        .reset_index()
        .rename(columns={"PROBE_ID": "unique_probe_ID_count"})
    )
    plt.clf()
    sns.set_theme(style="whitegrid")
    plt.figure(figsize=(20, 6))
    ax = sns.barplot(
        x="GENUS_SPECIES",
        y="unique_probe_ID_count",
        data=genus_species_df,
        color="gray",
    )
    ax.set_xticklabels(
        ax.get_xticklabels(),
        rotation=45,
        ha="right",
        va="top",
        rotation_mode="anchor",
    )
    ax.yaxis.set_major_locator(ticker.MaxNLocator(integer=True))
    plt.title("Number of unique probe IDs detected per GENUS_SPECIES")
    plt.savefig(
        os.path.join(PLOTS_DIR, "number_of_probes_per_genus_species.png"),
        bbox_inches="tight",
    )


def remove_promiscuous_probes(df):
    """
    Remove probes that have >10 counts in any negative control (NC or WA).
    Returns filtered DataFrame.
    """
    NC_df = df.query('sample_type == "NC" or sample_type == "WA"')
    promiscuous_probes = (
        NC_df.query("counts > 10")
        .groupby("PROBE_ID")["counts"]
        .sum()
        .sort_values(ascending=False)
    )
    promiscuous_probes_list = promiscuous_probes.index.tolist()
    return df[~df["PROBE_ID"].isin(promiscuous_probes_list)]


def plot_total_counts_per_sample(df):
    """
    Plot total counts per sample, before and after removing promiscuous probes.
    Generates four subplots: (NC+PL, WA+UN) x (all probes, filtered probes).
    """
    filtered_probes_df = remove_promiscuous_probes(df)
    grouped_df = (
        df.groupby(["sample_name", "sample_type"])["counts"].sum().reset_index()
    )
    filtered_probes_grouped_df = (
        filtered_probes_df.groupby(["sample_name", "sample_type"])["counts"]
        .sum()
        .reset_index()
    )
    group1 = ["NC", "PL"]
    group2 = ["WA", "UN"]
    palette = {
        "NC": "#555555",
        "PL": "#D55E00",
        "WA": "#555555",
        "UN": "#D55E00",
    }
    fig, axes = plt.subplots(2, 2, figsize=(24, 12), sharey=False)
    sns.set_theme(style="whitegrid")

    def order_sample_names(df, sample_types):
        """Order sample names: PL samples first, then NC (for group1)."""
        if set(sample_types) == set(["PL", "NC"]):
            pl_samples = df[df["sample_type"] == "PL"]["sample_name"].tolist()
            nc_samples = df[df["sample_type"] == "NC"]["sample_name"].tolist()
            return pl_samples + nc_samples
        return df["sample_name"].tolist()

    plot_data = [
        (
            "All counts (NC & PL)",
            grouped_df[grouped_df["sample_type"].isin(group1)],
            axes[0, 0],
            group1,
        ),
        (
            "All counts (WA & UN)",
            grouped_df[grouped_df["sample_type"].isin(group2)],
            axes[0, 1],
            group2,
        ),
        (
            "Filtered probes (NC & PL)",
            filtered_probes_grouped_df[
                filtered_probes_grouped_df["sample_type"].isin(group1)
            ],
            axes[1, 0],
            group1,
        ),
        (
            "Filtered probes (WA & UN)",
            filtered_probes_grouped_df[
                filtered_probes_grouped_df["sample_type"].isin(group2)
            ],
            axes[1, 1],
            group2,
        ),
    ]

    for title, df_plot, ax, sample_types in plot_data:
        order = order_sample_names(df_plot, sample_types)
        sns.barplot(
            x="sample_name",
            y="counts",
            data=df_plot,
            ax=ax,
            hue="sample_type",
            dodge=False,
            palette={k: palette[k] for k in sample_types},
            order=order,
        )
        ax.set_xticklabels(
            ax.get_xticklabels(),
            rotation=45,
            ha="right",
            va="top",
            rotation_mode="anchor",
            fontsize=10,
        )
        ax.set_title(title)
        ax.legend(title="Sample Type")
        ax.set_ylabel("Counts")

    plt.tight_layout()
    plt.savefig(
        os.path.join(PLOTS_DIR, "all_and_filtered_total_counts_per_sample.png"),
        bbox_inches="tight",
    )


def plot_total_counts_per_genus_species(df):
    """
    Plot total counts per GENUS_SPECIES across all samples.
    """
    genus_species_df = df.groupby("GENUS_SPECIES")["counts"].sum().reset_index()
    genus_species_df_sorted = genus_species_df.sort_values("counts", ascending=False)
    plt.clf()
    plt.figure(figsize=(20, 6))
    ax = sns.barplot(
        x="GENUS_SPECIES",
        y="counts",
        data=genus_species_df_sorted,
    )
    ax.set_xticklabels(
        ax.get_xticklabels(),
        rotation=45,
        ha="right",
        va="top",
        rotation_mode="anchor",
    )
    plt.title("Total counts per GENUS_SPECIES")
    plt.savefig(
        os.path.join(PLOTS_DIR, "total_counts_per_genus_species.png"),
        bbox_inches="tight",
    )


def plot_detection_heatmap(df, exclude_hpv=False):
    """
    Plot heatmap of normalized probe counts per sample (by GENUS_SPECIES).
    If exclude_hpv is True, remove Human_papillomavirus rows.
    """
    df = df[df["GENUS_SPECIES"].notna()]
    # Compute total counts per sample
    sample_totals = (
        df.groupby(["patient_ID", "sample_type"])["counts"].sum().reset_index()
    )
    sample_totals = sample_totals.set_index(["patient_ID", "sample_type"])["counts"]
    # Filter for detected probes and normalize
    filtered = (
        df.query("counts > 0")
        .groupby(["GENUS_SPECIES", "patient_ID", "sample_type"])["counts"]
        .sum()
        .reset_index()
    )
    filtered["normalized_counts"] = filtered.apply(
        lambda row: (
            row["counts"] / sample_totals.loc[(row["patient_ID"], row["sample_type"])]
            if sample_totals.loc[(row["patient_ID"], row["sample_type"])] > 0
            else 0
        ),
        axis=1,
    )
    pivot = filtered.pivot(
        index="GENUS_SPECIES",
        columns=["patient_ID", "sample_type"],
        values="normalized_counts",
    ).fillna(0)
    if exclude_hpv:
        pivot = pivot[~pivot.index.str.contains("Human_papillomavirus")]
    plt.clf()
    plt.figure(figsize=(20, 6))
    ax = sns.heatmap(pivot, cmap="viridis", cbar=True)
    ax.set_xticklabels(
        ax.get_xticklabels(),
        rotation=45,
        ha="right",
        va="top",
        rotation_mode="anchor",
    )
    title = "Heatmap of normalized probe counts per sample"
    if exclude_hpv:
        title += " (excluding HPV)"
    plt.title(title)
    filename = (
        "heatmap_of_normalized_probe_counts_per_sample_excluding_hpv.png"
        if exclude_hpv
        else "heatmap_of_normalized_probe_counts_per_sample.png"
    )
    plt.savefig(
        os.path.join(PLOTS_DIR, filename),
        bbox_inches="tight",
    )


def plot_neg_control_heatmap(df):
    """
    Plot heatmap of probe counts per negative control sample (by PROBE_ID).
    """
    df = df[df["PROBE_ID"].notna()]
    # Compute total counts per sample
    sample_totals = (
        df.groupby(["patient_ID", "sample_type"])["counts"].sum().reset_index()
    )
    sample_totals = sample_totals.set_index(["patient_ID", "sample_type"])["counts"]
    # Filter for detected probes
    filtered = (
        df.query("counts > 0")
        .groupby(["PROBE_ID", "patient_ID", "sample_type"])["counts"]
        .sum()
        .reset_index()
    )
    # Sort probes by total counts
    probe_total_counts = (
        filtered.groupby("PROBE_ID")["counts"].sum().sort_values(ascending=False)
    )
    sorted_probe_ids = probe_total_counts.index.tolist()
    pivot = filtered.pivot(
        index="PROBE_ID",
        columns=["patient_ID", "sample_type"],
        values="counts",
    ).fillna(0)
    pivot = pivot.loc[sorted_probe_ids]
    plt.clf()
    plt.figure(figsize=(20, 10))
    ax = sns.heatmap(pivot, cmap="viridis", cbar=True)
    ax.set_xticklabels(
        ax.get_xticklabels(),
        rotation=45,
        ha="right",
        va="top",
        rotation_mode="anchor",
    )
    plt.title("Heatmap of probe counts per negative control sample (by PROBE_ID)")
    plt.savefig(
        os.path.join(PLOTS_DIR, "heatmap_of_probe_counts_per_neg_control_by_probe.png"),
        bbox_inches="tight",
    )


def assess_probes_in_neg_controls(neg_controls_df):
    """
    Plot the number of probes with >10 reads in negative control samples.
    Shows how many probes are detected in how many negative controls.
    """
    neg_controls_summary_df = (
        neg_controls_df.groupby(["PROBE_ID", "sample_name"])["counts"]
        .sum()
        .reset_index()
    )
    high_read_probes = neg_controls_summary_df.query("counts > 10")
    high_read_probe_counts = (
        high_read_probes["PROBE_ID"]
        .value_counts()
        .reset_index(name="count")
        .sort_values(by="count", ascending=False)
    )
    plt.clf()
    high_read_probe_counts["count"].value_counts().sort_index().plot(
        kind="bar", figsize=(10, 6)
    )
    plt.title("Number of probes with >10 reads in negative control samples")
    plt.xlabel("Number of neg control samples with >10 reads")
    plt.ylabel("Number of probes")
    plt.savefig(
        os.path.join(PLOTS_DIR, "probes_in_neg_controls.png"), bbox_inches="tight"
    )


def main():
    """Main analysis workflow."""
    counts_df, probe_key_df = load_data()
    counts_df = preprocess_counts_df(counts_df)
    neg_controls_df = select_controls(counts_df)
    plot_unique_probe_counts(neg_controls_df)
    plot_total_counts_per_sample(counts_df)
    plot_total_counts_per_genus_species(counts_df)
    filtered_df = counts_df.sort_values(["sample_name"])
    plot_detection_heatmap(filtered_df, exclude_hpv=False)
    plot_detection_heatmap(filtered_df, exclude_hpv=True)
    plot_neg_control_heatmap(neg_controls_df)
    assess_probes_in_neg_controls(neg_controls_df)


if __name__ == "__main__":
    main()
