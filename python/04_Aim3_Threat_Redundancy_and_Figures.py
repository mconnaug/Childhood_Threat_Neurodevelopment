#!/usr/bin/env python3

# ============================================================
# AIM 3 - STEP 4
# REDUNDANCY REDUCTION + PUBLICATION FIGURES
#
# Uses the completed Threat pathway-enrichment output.
# DOES NOT rerun abagen, PLS, or enrichment.
#
# What it does:
#   1. Keeps FDR-significant GO / Reactome pathway terms.
#   2. Removes near-duplicate terms using gene-set Jaccard overlap.
#   3. Saves a transparent mapping of removed terms to the retained
#      representative term.
#   4. Creates one clean main pathway figure.
#   5. Creates one exploratory brain-relevant cell-type figure.
#
# Redundancy rule:
#   Terms are ranked by FDR, then absolute effect size.
#   A term is removed if its matched-gene Jaccard overlap is >= 0.50
#   with an already-retained term in the SAME EFFECT DIRECTION.
#
# Main pathway figure:
#   Top 10 positive + top 10 negative non-redundant terms.
#
# No new packages required.
# ============================================================

import os
import sys
import textwrap
import importlib.metadata

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# ============================================================
# SETTINGS / PATHS
# ============================================================

BASE = "/Users/michaelconnaughton/Desktop/Active_Projects/IMAGEN_PACNI_AHBA"

INPUT_FILE = os.path.join(
    BASE,
    "Aim3_Enrichment_results",
    "Aim3_Threat_rank_enrichment_ALL.csv"
)

OUTDIR = os.path.join(
    BASE,
    "Aim3_Enrichment_results",
    "Step4_redundancy_figures"
)

FDR_THRESHOLD = 0.05
JACCARD_THRESHOLD = 0.50

TOP_POSITIVE = 10
TOP_NEGATIVE = 10

os.makedirs(OUTDIR, exist_ok=True)


# ============================================================
# HELPERS
# ============================================================

def package_version(name):
    try:
        return importlib.metadata.version(name)
    except Exception:
        return "unknown"


def as_bool(series):
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)

    return (
        series.astype(str)
        .str.strip()
        .str.lower()
        .isin(["true", "1", "yes"])
    )


def parse_gene_set(value):
    if pd.isna(value):
        return set()

    return {
        gene.strip().upper()
        for gene in str(value).split(";")
        if gene.strip()
    }


def jaccard(a, b):
    if not a and not b:
        return 0.0

    union = a | b

    if not union:
        return 0.0

    return len(a & b) / len(union)


def shorten_term(term, width=48):
    term = str(term)

    # Remove GO identifier from display only.
    if " (GO:" in term:
        term = term.split(" (GO:")[0]

    return "\n".join(
        textwrap.wrap(
            term,
            width=width,
            break_long_words=False,
            break_on_hyphens=False
        )
    )


def reduce_redundancy(df, threshold=0.50):
    """
    Greedy redundancy reduction.

    Terms are processed by:
      1. lowest FDR
      2. largest absolute rank-biserial effect

    A candidate is removed if it overlaps by Jaccard >= threshold
    with an already-retained term in the same effect direction.

    Returns:
      retained dataframe
      mapping dataframe describing removed terms
    """

    work = df.copy()

    work["gene_set"] = work["matched_genes"].apply(parse_gene_set)
    work["abs_effect"] = work["rank_biserial"].abs()

    work = work.sort_values(
        ["FDR_library", "abs_effect"],
        ascending=[True, False]
    ).reset_index(drop=True)

    retained_rows = []
    removed_rows = []

    for _, row in work.iterrows():

        direction = row["direction"]
        genes = row["gene_set"]

        best_overlap = 0.0
        best_rep = None
        best_rep_library = None

        for rep in retained_rows:

            if rep["direction"] != direction:
                continue

            overlap = jaccard(
                genes,
                rep["gene_set"]
            )

            if overlap > best_overlap:
                best_overlap = overlap
                best_rep = rep["term"]
                best_rep_library = rep["library"]

        if best_overlap >= threshold:

            removed_rows.append({
                "removed_term": row["term"],
                "removed_library": row["library"],
                "direction": direction,
                "FDR_library": row["FDR_library"],
                "rank_biserial": row["rank_biserial"],
                "representative_term": best_rep,
                "representative_library": best_rep_library,
                "jaccard_overlap": best_overlap,
            })

        else:
            retained_rows.append(row.to_dict())

    retained = pd.DataFrame(retained_rows)

    if len(retained):
        retained = retained.drop(
            columns=["gene_set", "abs_effect"],
            errors="ignore"
        )

        retained = retained.sort_values(
            ["direction", "FDR_library", "rank_biserial"],
            ascending=[True, True, False]
        ).reset_index(drop=True)

    mapping = pd.DataFrame(removed_rows)

    if len(mapping):
        mapping = mapping.sort_values(
            ["jaccard_overlap", "FDR_library"],
            ascending=[False, True]
        ).reset_index(drop=True)

    return retained, mapping


def choose_main_plot_terms(nonredundant):

    positive = (
        nonredundant.loc[
            nonredundant["rank_biserial"] > 0
        ]
        .sort_values(
            ["FDR_library", "rank_biserial"],
            ascending=[True, False]
        )
        .head(TOP_POSITIVE)
    )

    negative = (
        nonredundant.loc[
            nonredundant["rank_biserial"] < 0
        ]
        .sort_values(
            ["FDR_library", "rank_biserial"],
            ascending=[True, True]
        )
        .head(TOP_NEGATIVE)
    )

    plot_df = pd.concat(
        [negative, positive],
        ignore_index=True
    )

    # Sort by effect so negative terms appear at one end and
    # positive terms at the other.
    plot_df = plot_df.sort_values(
        "rank_biserial",
        ascending=True
    ).reset_index(drop=True)

    return plot_df


def make_pathway_figure(plot_df):

    if len(plot_df) == 0:
        print("No pathway terms available for figure.")
        return

    labels = [
        shorten_term(x)
        for x in plot_df["term"]
    ]

    y = np.arange(
        len(plot_df)
    )

    fig_height = max(
        8,
        0.48 * len(plot_df)
    )

    fig, ax = plt.subplots(
        figsize=(10, fig_height)
    )

    # Use marker shape to distinguish source library.
    go_mask = (
        plot_df["library"]
        == "GO_Biological_Process_2025"
    )

    reactome_mask = (
        plot_df["library"]
        == "Reactome_Pathways_2024"
    )

    if go_mask.any():
        ax.scatter(
            plot_df.loc[go_mask, "rank_biserial"],
            y[go_mask.to_numpy()],
            marker="o",
            s=70,
            label="GO Biological Process"
        )

    if reactome_mask.any():
        ax.scatter(
            plot_df.loc[reactome_mask, "rank_biserial"],
            y[reactome_mask.to_numpy()],
            marker="s",
            s=70,
            label="Reactome"
        )

    # Connect each point to zero for readability.
    for yi, effect in zip(
        y,
        plot_df["rank_biserial"]
    ):
        ax.plot(
            [0, effect],
            [yi, yi],
            linewidth=1
        )

    ax.axvline(
        0,
        linewidth=1
    )

    ax.set_yticks(
        y
    )

    ax.set_yticklabels(
        labels,
        fontsize=9
    )

    ax.set_xlabel(
        "Rank-biserial enrichment effect"
    )

    ax.set_title(
        "Threat PLS1: non-redundant pathway enrichment"
    )

    ax.legend(
        frameon=False
    )

    ax.grid(
        axis="x",
        alpha=0.2
    )

    fig.tight_layout()

    png = os.path.join(
        OUTDIR,
        "Figure_Threat_PLS1_nonredundant_pathways.png"
    )

    pdf = os.path.join(
        OUTDIR,
        "Figure_Threat_PLS1_nonredundant_pathways.pdf"
    )

    fig.savefig(
        png,
        dpi=300,
        bbox_inches="tight"
    )

    fig.savefig(
        pdf,
        bbox_inches="tight"
    )

    plt.close(fig)


def make_celltype_figure(df):
    """
    Exploratory figure restricted to clearly brain-relevant labels.
    This avoids presenting obviously non-brain CellMarker hits
    as mechanistically specific findings.
    """

    if len(df) == 0:
        return

    keywords = [
        "astrocyte",
        "microglia",
        "microglial",
        "neuron",
        "neuronal",
        "oligodendro",
        "endothelial",
        "ependymal",
        "pericyte"
    ]

    pattern = "|".join(
        keywords
    )

    brain = df.loc[
        df["term"]
        .astype(str)
        .str.lower()
        .str.contains(
            pattern,
            regex=True,
            na=False
        )
    ].copy()

    if len(brain) == 0:
        print(
            "No brain-relevant CellMarker terms available for exploratory figure."
        )
        return

    brain = (
        brain.sort_values(
            ["FDR_library", "rank_biserial"],
            ascending=[True, False]
        )
        .head(15)
        .sort_values(
            "rank_biserial",
            ascending=True
        )
        .reset_index(drop=True)
    )

    labels = [
        shorten_term(x, width=44)
        for x in brain["term"]
    ]

    y = np.arange(
        len(brain)
    )

    fig_height = max(
        5,
        0.5 * len(brain)
    )

    fig, ax = plt.subplots(
        figsize=(10, fig_height)
    )

    ax.scatter(
        brain["rank_biserial"],
        y,
        s=70
    )

    for yi, effect in zip(
        y,
        brain["rank_biserial"]
    ):
        ax.plot(
            [0, effect],
            [yi, yi],
            linewidth=1
        )

    ax.axvline(
        0,
        linewidth=1
    )

    ax.set_yticks(
        y
    )

    ax.set_yticklabels(
        labels,
        fontsize=9
    )

    ax.set_xlabel(
        "Rank-biserial enrichment effect"
    )

    ax.set_title(
        "Threat PLS1: exploratory brain-relevant CellMarker enrichment"
    )

    ax.grid(
        axis="x",
        alpha=0.2
    )

    fig.tight_layout()

    fig.savefig(
        os.path.join(
            OUTDIR,
            "Figure_Threat_PLS1_brain_celltypes_exploratory.png"
        ),
        dpi=300,
        bbox_inches="tight"
    )

    fig.savefig(
        os.path.join(
            OUTDIR,
            "Figure_Threat_PLS1_brain_celltypes_exploratory.pdf"
        ),
        bbox_inches="tight"
    )

    plt.close(fig)

    brain.to_csv(
        os.path.join(
            OUTDIR,
            "Aim3_Threat_brain_celltypes_exploratory_figure_terms.csv"
        ),
        index=False
    )


# ============================================================
# MAIN
# ============================================================

def main():

    print("\n" + "=" * 60)
    print("SOFTWARE")
    print("=" * 60)

    print("Python:", sys.version.split()[0])
    print("pandas:", pd.__version__)
    print("numpy:", np.__version__)
    print("matplotlib:", package_version("matplotlib"))

    # --------------------------------------------------------
    # Load enrichment results
    # --------------------------------------------------------

    if not os.path.exists(INPUT_FILE):

        raise FileNotFoundError(
            "Could not find enrichment result file:\n"
            f"{INPUT_FILE}"
        )

    results = pd.read_csv(
        INPUT_FILE
    )

    required = {
        "library",
        "category",
        "term",
        "rank_biserial",
        "FDR_library",
        "matched_genes"
    }

    missing = required.difference(
        results.columns
    )

    if missing:

        raise ValueError(
            f"Input is missing columns: {sorted(missing)}"
        )

    results["rank_biserial"] = pd.to_numeric(
        results["rank_biserial"],
        errors="coerce"
    )

    results["FDR_library"] = pd.to_numeric(
        results["FDR_library"],
        errors="coerce"
    )

    if "direction" not in results.columns:

        results["direction"] = np.where(
            results["rank_biserial"] > 0,
            "positive",
            np.where(
                results["rank_biserial"] < 0,
                "negative",
                "zero"
            )
        )

    # --------------------------------------------------------
    # Significant pathways
    # --------------------------------------------------------

    pathways = results.loc[
        (results["category"] == "pathway")
        & (results["FDR_library"] < FDR_THRESHOLD)
        & results["rank_biserial"].notna()
    ].copy()

    print("\n" + "=" * 60)
    print("PATHWAY REDUNDANCY REDUCTION")
    print("=" * 60)

    print(
        "FDR-significant pathway terms before reduction:",
        len(pathways)
    )

    nonredundant, mapping = reduce_redundancy(
        pathways,
        threshold=JACCARD_THRESHOLD
    )

    print(
        "Non-redundant pathway terms retained:",
        len(nonredundant)
    )

    print(
        "Near-duplicate terms removed:",
        len(mapping)
    )

    print(
        "Jaccard threshold:",
        JACCARD_THRESHOLD
    )

    # Save all significant terms before reduction.
    pathways.to_csv(
        os.path.join(
            OUTDIR,
            "Aim3_Threat_Pathways_FDR05_before_redundancy_reduction.csv"
        ),
        index=False
    )

    # Save reduced set.
    nonredundant.to_csv(
        os.path.join(
            OUTDIR,
            "Aim3_Threat_Pathways_FDR05_nonredundant.csv"
        ),
        index=False
    )

    # Save exactly what was removed and why.
    mapping.to_csv(
        os.path.join(
            OUTDIR,
            "Aim3_Threat_Pathways_redundancy_mapping.csv"
        ),
        index=False
    )

    # --------------------------------------------------------
    # Main figure
    # --------------------------------------------------------

    plot_df = choose_main_plot_terms(
        nonredundant
    )

    plot_df.to_csv(
        os.path.join(
            OUTDIR,
            "Aim3_Threat_Pathways_main_figure_terms.csv"
        ),
        index=False
    )

    print("\nMain figure terms:")
    print(
        plot_df[
            [
                "library",
                "term",
                "rank_biserial",
                "FDR_library"
            ]
        ].to_string(
            index=False
        )
    )

    make_pathway_figure(
        plot_df
    )

    # --------------------------------------------------------
    # Exploratory cell-type figure
    # --------------------------------------------------------

    celltypes = results.loc[
        (results["category"] == "cell_type_exploratory")
        & (results["FDR_library"] < FDR_THRESHOLD)
        & results["rank_biserial"].notna()
    ].copy()

    make_celltype_figure(
        celltypes
    )

    # --------------------------------------------------------
    # Final summary
    # --------------------------------------------------------

    print("\n" + "=" * 60)
    print("STEP 4 COMPLETE")
    print("=" * 60)

    print(
        "Main pathway figure includes:",
        int((plot_df["rank_biserial"] > 0).sum()),
        "positive and",
        int((plot_df["rank_biserial"] < 0).sum()),
        "negative terms."
    )

    print("\nResults saved to:")
    print(OUTDIR)


if __name__ == "__main__":
    main()
