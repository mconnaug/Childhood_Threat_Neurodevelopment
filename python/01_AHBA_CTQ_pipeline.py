#!/usr/bin/env python3

import os
import sys
import warnings
import importlib.metadata

import numpy as np
import pandas as pd
import scipy
from scipy.stats import spearmanr
import abagen


# ============================================================
# AIM 3 - AHBA IMAGING TRANSCRIPTOMICS
# THREAT + DEPRIVATION
#
# Imaging phenotypes:
#   83-region GAMM t-statistic map for Threat
#   83-region GAMM t-statistic map for Deprivation
#
# Transcriptomic phenotype:
#   Desikan-Killiany 83-region AHBA expression matrix
#
# This script:
#   1. Loads the final Aim 2 83-region GAMM results
#   2. Matches all regions exactly to the abagen DK83 atlas
#   3. Runs abagen once
#   4. Saves expression, sample counts, and methods report
#   5. Runs gene-wise Spearman correlations separately for
#      Threat and Deprivation
#   6. Applies FDR separately within each adversity dimension
#   7. Compares Threat and Deprivation transcriptomic profiles
#
# Primary Aim 2 maps used here:
#   t_threat_simple
#   t_deprivation_simple
#
# These are used because no FDR-significant age interactions
# were detected in Aim 2.
# ============================================================


# ============================================================
# PATHS
# ============================================================

BASE_DIR = (
    "/Users/michaelconnaughton/Desktop/Active_Projects/"
    "IMAGEN_PACNI_AHBA"
)

PROJECT_DIR = os.path.join(
    BASE_DIR,
    "Aim3_abagen"
)

EFFECTS_FILE = os.path.join(
    BASE_DIR,
    "Aim2_GAMM_results",
    "Aim2_All83_CTQ_DevelopmentalTrajectory_GAMM.csv"
)

DATA_DIR = os.path.join(
    PROJECT_DIR,
    "abagen-data"
)

OUTPUT_DIR = os.path.join(
    PROJECT_DIR,
    "outputs_CTQ"
)


# ============================================================
# FDR FUNCTION
# ============================================================

def benjamini_hochberg(pvalues):
    pvalues = np.asarray(pvalues, dtype=float)

    qvalues = np.full(
        pvalues.shape,
        np.nan
    )

    valid = np.isfinite(
        pvalues
    )

    p = pvalues[valid]

    if len(p) == 0:
        return qvalues

    order = np.argsort(
        p
    )

    ranked = p[order]

    m = len(
        ranked
    )

    q = (
        ranked
        * m
        / np.arange(
            1,
            m + 1
        )
    )

    q = np.minimum.accumulate(
        q[::-1]
    )[::-1]

    q = np.clip(
        q,
        0,
        1
    )

    corrected = np.empty(
        m
    )

    corrected[order] = q

    qvalues[valid] = corrected

    return qvalues


# ============================================================
# GENE-WISE SPEARMAN ANALYSIS
# ============================================================

def run_gene_correlations(expression_matrix, imaging_map, phenotype_name):

    print("\n==========================================")
    print(f"GENE ASSOCIATION ANALYSIS: {phenotype_name.upper()}")
    print("==========================================")

    if len(expression_matrix) != len(imaging_map):
        raise ValueError(
            f"{phenotype_name}: expression and imaging map lengths differ"
        )

    if imaging_map.isna().any():
        raise ValueError(
            f"{phenotype_name}: imaging map contains missing values"
        )

    gene_results = []

    for gene in expression_matrix.columns:

        rho, p = spearmanr(
            expression_matrix[gene].astype(float),
            imaging_map.astype(float),
            nan_policy="omit"
        )

        gene_results.append(
            (
                gene,
                rho,
                p
            )
        )

    results = pd.DataFrame(
        gene_results,
        columns=[
            "gene",
            "rho",
            "p"
        ]
    )

    if len(results) != expression_matrix.shape[1]:
        raise ValueError(
            f"{phenotype_name}: gene analysis did not return all genes"
        )

    # FDR is applied separately for Threat and Deprivation.
    results["p_FDR"] = benjamini_hochberg(
        results["p"].values
    )

    results["abs_rho"] = results["rho"].abs()

    results = (
        results
        .sort_values(
            "rho",
            ascending=False
        )
        .reset_index(
            drop=True
        )
    )

    n_fdr = int(
        (
            results["p_FDR"] < 0.05
        ).sum()
    )

    print(
        "Regions analysed:",
        expression_matrix.shape[0]
    )

    print(
        "Genes analysed:",
        expression_matrix.shape[1]
    )

    print(
        "FDR < .05:",
        n_fdr
    )

    return results


# ============================================================
# MAIN ANALYSIS
# ============================================================

def main():

    # --------------------------------------------------------
    # Reduce known warning noise
    # --------------------------------------------------------

    warnings.filterwarnings(
        "ignore",
        message="pkg_resources is deprecated as an API.*"
    )

    warnings.filterwarnings(
        "ignore",
        category=FutureWarning
    )


    # --------------------------------------------------------
    # Create output folders
    # --------------------------------------------------------

    os.makedirs(
        DATA_DIR,
        exist_ok=True
    )

    os.makedirs(
        OUTPUT_DIR,
        exist_ok=True
    )


    # --------------------------------------------------------
    # Software versions
    # --------------------------------------------------------

    print("\n==========================================")
    print("SOFTWARE")
    print("==========================================")

    print(
        "Python:",
        sys.version.split()[0]
    )

    print(
        "pandas:",
        pd.__version__
    )

    print(
        "numpy:",
        np.__version__
    )

    print(
        "scipy:",
        scipy.__version__
    )

    print(
        "abagen:",
        abagen.__version__
    )


    # --------------------------------------------------------
    # Load Aim 2 CTQ effects
    # --------------------------------------------------------

    effects = pd.read_csv(
        EFFECTS_FILE
    )

    print(
        "\nAim 2 CTQ effects:",
        effects.shape
    )

    required_columns = [
        "region",
        "t_threat_simple",
        "t_deprivation_simple"
    ]

    missing_columns = [
        column
        for column in required_columns
        if column not in effects.columns
    ]

    if missing_columns:
        raise ValueError(
            f"Missing Aim 2 columns: {missing_columns}"
        )

    if len(effects) != 83:
        raise ValueError(
            f"Expected 83 regions, found {len(effects)}"
        )

    if effects["region"].duplicated().any():
        raise ValueError(
            "Duplicate GAM regions found"
        )

    if effects["t_threat_simple"].isna().any():
        raise ValueError(
            "Missing t_threat_simple values"
        )

    if effects["t_deprivation_simple"].isna().any():
        raise ValueError(
            "Missing t_deprivation_simple values"
        )

    print(
        "83 CTQ GAM regions confirmed."
    )


    # --------------------------------------------------------
    # Load Desikan-Killiany atlas
    # --------------------------------------------------------

    atlas = (
        abagen.fetch_desikan_killiany()
    )

    atlas_info = pd.read_csv(
        atlas["info"]
    )

    print(
        "Atlas:",
        atlas_info.shape
    )

    if len(atlas_info) != 83:
        raise ValueError(
            f"Expected 83 atlas regions, found {len(atlas_info)}"
        )


    # --------------------------------------------------------
    # Clean Aim 2 region names
    # --------------------------------------------------------

    e = (
        effects["region"]
        .str.lower()
        .str.replace(
            "_volume",
            "",
            regex=False
        )
        .str.replace(
            "_",
            "",
            regex=False
        )
        .str.replace(
            ".",
            "",
            regex=False
        )
        .str.replace(
            "-",
            "",
            regex=False
        )
        .str.replace(
            " ",
            "",
            regex=False
        )
    )

    effects["hemi"] = ""

    effects.loc[
        e.str.startswith("lh"),
        "hemi"
    ] = "L"

    effects.loc[
        e.str.startswith("rh"),
        "hemi"
    ] = "R"

    effects.loc[
        e.str.startswith("left"),
        "hemi"
    ] = "L"

    effects.loc[
        e.str.startswith("right"),
        "hemi"
    ] = "R"

    effects.loc[
        e.eq("brainstem"),
        "hemi"
    ] = "B"

    if (effects["hemi"] == "").any():

        bad = effects.loc[
            effects["hemi"] == "",
            "region"
        ].tolist()

        raise ValueError(
            f"Could not determine hemisphere: {bad}"
        )

    effects["label_clean"] = e

    mask = e.str.startswith("lh")

    effects.loc[
        mask,
        "label_clean"
    ] = e[mask].str[2:]

    mask = e.str.startswith("rh")

    effects.loc[
        mask,
        "label_clean"
    ] = e[mask].str[2:]

    mask = e.str.startswith("left")

    effects.loc[
        mask,
        "label_clean"
    ] = e[mask].str[4:]

    mask = e.str.startswith("right")

    effects.loc[
        mask,
        "label_clean"
    ] = e[mask].str[5:]

    effects["region_key"] = (
        effects["hemi"]
        + "_"
        + effects["label_clean"]
    )


    # --------------------------------------------------------
    # Create atlas region keys
    # --------------------------------------------------------

    atlas_info["region_key"] = (
        atlas_info["hemisphere"]
        .astype(str)
        + "_"
        + atlas_info["label"]
        .str.lower()
    )


    # --------------------------------------------------------
    # Verify exact 83/83 region match
    # --------------------------------------------------------

    gam_keys = set(
        effects["region_key"]
    )

    atlas_keys = set(
        atlas_info["region_key"]
    )

    if atlas_keys != gam_keys:

        print(
            "Atlas only:",
            atlas_keys - gam_keys
        )

        print(
            "GAM only:",
            gam_keys - atlas_keys
        )

        raise ValueError(
            "Atlas/GAM region mismatch"
        )


    mapping = atlas_info.merge(
        effects[
            [
                "region",
                "region_key",
                "t_threat_simple",
                "t_deprivation_simple"
            ]
        ],
        on="region_key",
        how="left"
    )

    n_threat_matched = (
        mapping["t_threat_simple"]
        .notna()
        .sum()
    )

    n_deprivation_matched = (
        mapping["t_deprivation_simple"]
        .notna()
        .sum()
    )

    print(
        "Threat regions matched:",
        n_threat_matched,
        "/ 83"
    )

    print(
        "Deprivation regions matched:",
        n_deprivation_matched,
        "/ 83"
    )

    if n_threat_matched != 83 or n_deprivation_matched != 83:
        raise ValueError(
            "Not all CTQ regions matched"
        )

    if mapping["region_key"].duplicated().any():
        raise ValueError(
            "Duplicate region mapping"
        )


    # --------------------------------------------------------
    # Save region mapping
    # --------------------------------------------------------

    mapping.to_csv(
        os.path.join(
            OUTPUT_DIR,
            "DK83_CTQ_region_mapping.csv"
        ),
        index=False
    )


    phenotype = (
        mapping[
            [
                "id",
                "label",
                "hemisphere",
                "structure",
                "region",
                "region_key",
                "t_threat_simple",
                "t_deprivation_simple"
            ]
        ]
        .sort_values(
            "id"
        )
    )


    phenotype.to_csv(
        os.path.join(
            OUTPUT_DIR,
            "DK83_CTQ_tmaps_atlas_order.csv"
        ),
        index=False
    )


    # --------------------------------------------------------
    # Run abagen
    # --------------------------------------------------------

    print("\n==========================================")
    print("RUNNING ABAGEN")
    print("==========================================")

    expression, counts, report = (
        abagen.get_expression_data(
            atlas["image"],
            atlas_info=atlas["info"],
            donors="all",
            data_dir=DATA_DIR,
            norm_structures=True,
            return_counts=True,
            return_report=True,
            verbose=1,
            n_proc=1
        )
    )


    # --------------------------------------------------------
    # Check AHBA output
    # --------------------------------------------------------

    print("\n==========================================")
    print("ABAGEN COMPLETE")
    print("==========================================")

    print(
        "Expression matrix:",
        expression.shape
    )

    print(
        "Counts matrix:",
        counts.shape
    )

    if expression.shape[0] != 83:
        raise ValueError(
            "AHBA expression does not contain 83 atlas rows"
        )

    expression.index = expression.index.astype(int)
    expression.index.name = "id"

    missing_regions = (
        expression.index[
            expression
            .isna()
            .all(axis=1)
        ]
        .tolist()
    )

    print(
        "Regions with no expression:",
        missing_regions
    )

    missing_info = atlas_info[
        atlas_info["id"].isin(
            missing_regions
        )
    ][
        [
            "id",
            "label",
            "hemisphere",
            "structure"
        ]
    ]

    if len(missing_info) > 0:

        print(
            "\nMissing-region details:"
        )

        print(
            missing_info.to_string(
                index=False
            )
        )


    # --------------------------------------------------------
    # Save AHBA data
    # --------------------------------------------------------

    expression.to_csv(
        os.path.join(
            OUTPUT_DIR,
            "AHBA_DK83_expression.csv"
        )
    )

    counts.to_csv(
        os.path.join(
            OUTPUT_DIR,
            "AHBA_DK83_sample_counts.csv"
        )
    )

    atlas_info.to_csv(
        os.path.join(
            OUTPUT_DIR,
            "AHBA_DK83_atlas_info.csv"
        ),
        index=False
    )

    with open(
        os.path.join(
            OUTPUT_DIR,
            "AHBA_DK83_methods.txt"
        ),
        "w"
    ) as f:

        f.write(
            report
        )


    # --------------------------------------------------------
    # Primary analysis: observed AHBA regions only
    # --------------------------------------------------------

    expression_primary = (
        expression
        .dropna(
            axis=0,
            how="all"
        )
        .copy()
    )

    expression_primary.index = (
        expression_primary.index
        .astype(int)
    )

    expression_primary.index.name = "id"


    phenotype_primary = (
        phenotype
        .set_index("id")
        .loc[
            expression_primary.index
        ]
        .copy()
    )

    phenotype_primary.index.name = "id"


    if not expression_primary.index.equals(
        phenotype_primary.index
    ):
        raise ValueError(
            "Expression and CTQ phenotype are misaligned"
        )


    threat_map = (
        phenotype_primary[
            "t_threat_simple"
        ]
        .astype(float)
    )


    deprivation_map = (
        phenotype_primary[
            "t_deprivation_simple"
        ]
        .astype(float)
    )


    print("\n==========================================")
    print("PRIMARY CTQ GENE ASSOCIATION ANALYSES")
    print("==========================================")

    print(
        "Regions analysed:",
        expression_primary.shape[0]
    )

    print(
        "Genes analysed:",
        expression_primary.shape[1]
    )


    # --------------------------------------------------------
    # Save exact primary regions used
    # --------------------------------------------------------

    regions_used = (
        phenotype_primary
        .reset_index()
    )

    regions_used.to_csv(
        os.path.join(
            OUTPUT_DIR,
            "AHBA_CTQ_primary_regions_used.csv"
        ),
        index=False
    )


    # --------------------------------------------------------
    # Threat gene-wise correlations
    # --------------------------------------------------------

    threat_results = run_gene_correlations(
        expression_primary,
        threat_map,
        "Threat"
    )

    threat_results.to_csv(
        os.path.join(
            OUTPUT_DIR,
            "AHBA_Threat_gene_correlations.csv"
        ),
        index=False
    )


    # --------------------------------------------------------
    # Deprivation gene-wise correlations
    # --------------------------------------------------------

    deprivation_results = run_gene_correlations(
        expression_primary,
        deprivation_map,
        "Deprivation"
    )

    deprivation_results.to_csv(
        os.path.join(
            OUTPUT_DIR,
            "AHBA_Deprivation_gene_correlations.csv"
        ),
        index=False
    )


    # --------------------------------------------------------
    # Direct Threat vs Deprivation gene comparison
    # --------------------------------------------------------

    gene_comparison = threat_results[
        [
            "gene",
            "rho",
            "p",
            "p_FDR"
        ]
    ].merge(
        deprivation_results[
            [
                "gene",
                "rho",
                "p",
                "p_FDR"
            ]
        ],
        on="gene",
        how="inner",
        suffixes=(
            "_threat",
            "_deprivation"
        )
    )


    gene_profile_rho, gene_profile_p = spearmanr(
        gene_comparison["rho_threat"],
        gene_comparison["rho_deprivation"],
        nan_policy="omit"
    )


    gene_comparison["FDR_threat"] = (
        gene_comparison["p_FDR_threat"] < 0.05
    )

    gene_comparison["FDR_deprivation"] = (
        gene_comparison["p_FDR_deprivation"] < 0.05
    )

    gene_comparison["FDR_overlap"] = (
        gene_comparison["FDR_threat"]
        & gene_comparison["FDR_deprivation"]
    )


    gene_comparison.to_csv(
        os.path.join(
            OUTPUT_DIR,
            "AHBA_Threat_Deprivation_gene_comparison.csv"
        ),
        index=False
    )


    comparison_summary = pd.DataFrame(
        {
            "metric": [
                "Threat FDR genes",
                "Deprivation FDR genes",
                "FDR overlap genes",
                "Threat-Deprivation gene-profile Spearman rho",
                "Threat-Deprivation gene-profile Spearman p"
            ],
            "value": [
                int(gene_comparison["FDR_threat"].sum()),
                int(gene_comparison["FDR_deprivation"].sum()),
                int(gene_comparison["FDR_overlap"].sum()),
                gene_profile_rho,
                gene_profile_p
            ]
        }
    )


    comparison_summary.to_csv(
        os.path.join(
            OUTPUT_DIR,
            "AHBA_Threat_Deprivation_comparison_summary.csv"
        ),
        index=False
    )


    # --------------------------------------------------------
    # Save top positive / negative genes
    # --------------------------------------------------------

    threat_results.head(50).to_csv(
        os.path.join(
            OUTPUT_DIR,
            "AHBA_Threat_top50_positive_genes.csv"
        ),
        index=False
    )

    (
        threat_results
        .sort_values(
            "rho"
        )
        .head(50)
        .to_csv(
            os.path.join(
                OUTPUT_DIR,
                "AHBA_Threat_top50_negative_genes.csv"
            ),
            index=False
        )
    )


    deprivation_results.head(50).to_csv(
        os.path.join(
            OUTPUT_DIR,
            "AHBA_Deprivation_top50_positive_genes.csv"
        ),
        index=False
    )

    (
        deprivation_results
        .sort_values(
            "rho"
        )
        .head(50)
        .to_csv(
            os.path.join(
                OUTPUT_DIR,
                "AHBA_Deprivation_top50_negative_genes.csv"
            ),
            index=False
        )
    )


    # --------------------------------------------------------
    # Save software versions
    # --------------------------------------------------------

    abagen_version = importlib.metadata.version(
        "abagen"
    )

    versions = (
        f"Python: {sys.version}\n"
        f"pandas: {pd.__version__}\n"
        f"numpy: {np.__version__}\n"
        f"scipy: {scipy.__version__}\n"
        f"abagen: {abagen_version}\n"
    )

    with open(
        os.path.join(
            OUTPUT_DIR,
            "software_versions.txt"
        ),
        "w"
    ) as f:

        f.write(
            versions
        )


    # --------------------------------------------------------
    # Final validation
    # --------------------------------------------------------

    n_threat_fdr = int(
        (
            threat_results["p_FDR"] < 0.05
        ).sum()
    )

    n_deprivation_fdr = int(
        (
            deprivation_results["p_FDR"] < 0.05
        ).sum()
    )

    n_overlap_fdr = int(
        gene_comparison["FDR_overlap"].sum()
    )


    print("\n==========================================")
    print("VALIDATION")
    print("==========================================")

    print(
        "Expression:",
        expression.shape
    )

    print(
        "Primary regions:",
        len(regions_used)
    )

    print(
        "Threat gene results:",
        threat_results.shape
    )

    print(
        "Deprivation gene results:",
        deprivation_results.shape
    )

    print(
        "Threat FDR < .05:",
        n_threat_fdr
    )

    print(
        "Deprivation FDR < .05:",
        n_deprivation_fdr
    )

    print(
        "FDR overlap genes:",
        n_overlap_fdr
    )

    print(
        "Threat-Deprivation gene-profile Spearman rho:",
        gene_profile_rho
    )


    print(
        "\nTop 10 Threat positive genes:"
    )

    print(
        threat_results[
            [
                "gene",
                "rho",
                "p",
                "p_FDR"
            ]
        ]
        .head(10)
        .to_string(
            index=False
        )
    )


    print(
        "\nTop 10 Threat negative genes:"
    )

    print(
        threat_results[
            [
                "gene",
                "rho",
                "p",
                "p_FDR"
            ]
        ]
        .tail(10)
        .sort_values(
            "rho"
        )
        .to_string(
            index=False
        )
    )


    print(
        "\nTop 10 Deprivation positive genes:"
    )

    print(
        deprivation_results[
            [
                "gene",
                "rho",
                "p",
                "p_FDR"
            ]
        ]
        .head(10)
        .to_string(
            index=False
        )
    )


    print(
        "\nTop 10 Deprivation negative genes:"
    )

    print(
        deprivation_results[
            [
                "gene",
                "rho",
                "p",
                "p_FDR"
            ]
        ]
        .tail(10)
        .sort_values(
            "rho"
        )
        .to_string(
            index=False
        )
    )


    print(
        "\nOutputs saved to:"
    )

    print(
        OUTPUT_DIR
    )


if __name__ == "__main__":
    main()
