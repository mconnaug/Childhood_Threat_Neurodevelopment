#!/usr/bin/env python3

# ============================================================
# AIM 3 - STEP 2
# THREAT / DEPRIVATION IMAGING TRANSCRIPTOMICS: PLS1
#
# Uses the completed abagen outputs from Step 1.
# DOES NOT rerun abagen.
#
# Primary tests:
#   Threat 83-region GAMM t-map -> AHBA PLS1
#   Deprivation 83-region GAMM t-map -> AHBA PLS1
#
# Two DK83 regions have no AHBA expression, so the actual
# PLS analyses use the 81 observed regions.
#
# Inference:
#   5000 Moran spatial nulls per phenotype
#   Holm correction across the 2 primary PLS tests
#
# Gene ranking:
#   1000 paired regional bootstraps
# ============================================================

import os
import sys
import importlib.metadata

import numpy as np
import pandas as pd
import scipy
from scipy.spatial.distance import cdist

import abagen
import nibabel as nib

try:
    from brainspace.null_models import MoranRandomization
except ImportError as exc:
    raise ImportError(
        "BrainSpace is required. Install once with: "
        "python3 -m pip install brainspace==0.3.0"
    ) from exc


# ============================================================
# SETTINGS / PATHS
# ============================================================

SEED = 12345
N_SPATIAL_PERM = 5000
N_BOOT = 1000

BASE = "/Users/michaelconnaughton/Desktop/Active_Projects/IMAGEN_PACNI_AHBA"
INPUT_DIR = os.path.join(BASE, "Aim3_abagen", "outputs_CTQ")
OUTDIR = os.path.join(BASE, "Aim3_PLS_results")

EXPRESSION_FILE = os.path.join(INPUT_DIR, "AHBA_DK83_expression.csv")
REGIONS_FILE = os.path.join(INPUT_DIR, "AHBA_CTQ_primary_regions_used.csv")

os.makedirs(OUTDIR, exist_ok=True)


# ============================================================
# BASIC FUNCTIONS
# ============================================================

def zscore_vector(y):
    y = np.asarray(y, dtype=float)
    sd = np.std(y, ddof=1)
    if not np.isfinite(sd) or sd == 0:
        raise ValueError("Phenotype has zero or invalid variance.")
    return (y - np.mean(y)) / sd


def standardize_genes(x):
    mean = np.mean(x, axis=0)
    sd = np.std(x, axis=0, ddof=1)
    good = np.isfinite(mean) & np.isfinite(sd) & (sd > 0)
    x = x[:, good]
    return (x - mean[good]) / sd[good], good


def holm_adjust(pvalues):
    p = np.asarray(pvalues, dtype=float)
    m = len(p)
    order = np.argsort(p)
    ranked = p[order]
    adj_ranked = np.maximum.accumulate((m - np.arange(m)) * ranked)
    adj_ranked = np.clip(adj_ranked, 0, 1)
    adjusted = np.empty(m, dtype=float)
    adjusted[order] = adj_ranked
    return adjusted


# ============================================================
# PLS1
# ============================================================

def fit_pls1(x_z, y):
    y_z = zscore_vector(y)

    covariance_vector = (x_z.T @ y_z) / (len(y_z) - 1)
    covariance_strength = np.linalg.norm(covariance_vector)

    if not np.isfinite(covariance_strength) or covariance_strength == 0:
        raise ValueError("PLS1 covariance vector could not be estimated.")

    weights = covariance_vector / covariance_strength
    scores = x_z @ weights
    r = np.corrcoef(scores, y_z)[0, 1]

    if r < 0:
        weights = -weights
        scores = -scores
        r = -r

    return {
        "y_z": y_z,
        "weights": weights,
        "scores": scores,
        "covariance": float(covariance_strength),
        "r": float(r),
        "r2": float(r ** 2)
    }


# ============================================================
# DK83 SPATIAL WEIGHTS
# ============================================================

def make_spatial_weights(region_ids):
    atlas = abagen.fetch_desikan_killiany()
    atlas_image = atlas["image"]
    img = nib.load(atlas_image) if isinstance(atlas_image, (str, os.PathLike)) else atlas_image
    data = np.asanyarray(img.dataobj)

    centroids = []

    for region_id in region_ids:
        voxels = np.argwhere(data == int(region_id))
        if len(voxels) == 0:
            raise ValueError(f"No atlas voxels found for region ID {region_id}.")
        voxel_centroid = voxels.mean(axis=0)
        centroids.append(nib.affines.apply_affine(img.affine, voxel_centroid))

    centroids = np.asarray(centroids, dtype=float)
    distance = cdist(centroids, centroids)
    weights = np.zeros_like(distance)
    mask = distance > 0
    weights[mask] = 1.0 / distance[mask]
    np.fill_diagonal(weights, 0.0)

    return centroids, weights


# ============================================================
# SPATIAL-NULL TEST
# ============================================================

def spatial_null_test(x_z, y, spatial_weights, observed_covariance, n_perm, seed):
    msr = MoranRandomization(
        n_rep=n_perm,
        procedure="singleton",
        spectrum="nonzero",
        tol=1e-6,
        random_state=seed
    )

    msr.fit(spatial_weights)
    null_maps = np.asarray(msr.randomize(np.asarray(y, dtype=float)))

    if null_maps.shape[1] != len(y):
        if null_maps.shape[0] == len(y):
            null_maps = null_maps.T
        else:
            raise ValueError(f"Unexpected Moran-null shape: {null_maps.shape}")

    null_covariance = np.empty(len(null_maps), dtype=float)

    for i, null_y in enumerate(null_maps):
        null_covariance[i] = fit_pls1(x_z, null_y)["covariance"]

    p_spatial = (1 + np.sum(null_covariance >= observed_covariance)) / (len(null_covariance) + 1)

    return float(p_spatial), null_covariance


# ============================================================
# BOOTSTRAP GENE WEIGHTS
# ============================================================

def bootstrap_weights(x_z, y, observed_weights, n_boot, seed):
    rng = np.random.default_rng(seed)
    n_regions, n_genes = x_z.shape
    boot = np.empty((n_boot, n_genes), dtype=np.float32)

    for b in range(n_boot):
        idx = rng.integers(0, n_regions, size=n_regions)
        fit = fit_pls1(x_z[idx], np.asarray(y)[idx])
        w = fit["weights"]

        if np.dot(w, observed_weights) < 0:
            w = -w

        boot[b] = w

    bootstrap_se = np.std(boot, axis=0, ddof=1)
    bootstrap_ratio = np.divide(
        observed_weights,
        bootstrap_se,
        out=np.full(n_genes, np.nan),
        where=bootstrap_se > 0
    )

    return bootstrap_se, bootstrap_ratio


# ============================================================
# RUN ONE PHENOTYPE
# ============================================================

def run_analysis(name, y, x_z, genes, regions, spatial_weights, seed):
    print("\n==========================================")
    print(f"PLS1: {name.upper()}")
    print("==========================================")

    observed = fit_pls1(x_z, y)

    print("PLS1 covariance:", round(observed["covariance"], 6))
    print("PLS1 score-map r:", round(observed["r"], 6))
    print("PLS1 score-map r2:", round(observed["r2"], 6))

    print(f"Running {N_SPATIAL_PERM} Moran spatial nulls...")
    spatial_p, null_covariance = spatial_null_test(
        x_z, y, spatial_weights, observed["covariance"], N_SPATIAL_PERM, seed
    )
    print("Spatial-null p:", spatial_p)

    print(f"Running {N_BOOT} gene-weight bootstraps...")
    bootstrap_se, bootstrap_ratio = bootstrap_weights(
        x_z, y, observed["weights"], N_BOOT, seed
    )

    gene_results = pd.DataFrame({
        "gene": genes,
        "PLS1_weight": observed["weights"],
        "bootstrap_SE": bootstrap_se,
        "bootstrap_ratio": bootstrap_ratio
    }).sort_values("bootstrap_ratio", ascending=False).reset_index(drop=True)

    gene_results["rank"] = np.arange(1, len(gene_results) + 1)

    regional_results = regions.copy()
    regional_results[f"{name.lower()}_t"] = np.asarray(y)
    regional_results[f"{name.lower()}_t_z"] = observed["y_z"]
    regional_results["PLS1_score"] = observed["scores"]

    summary = pd.DataFrame({
        "phenotype": [name],
        "n_regions": [x_z.shape[0]],
        "n_genes": [x_z.shape[1]],
        "PLS1_covariance": [observed["covariance"]],
        "PLS1_r": [observed["r"]],
        "PLS1_r2": [observed["r2"]],
        "spatial_p": [spatial_p]
    })

    prefix = os.path.join(OUTDIR, f"Aim3_{name}")

    gene_results.to_csv(prefix + "_PLS1_gene_ranking.csv", index=False)
    regional_results.to_csv(prefix + "_PLS1_region_scores.csv", index=False)
    pd.DataFrame({"PLS1_covariance": null_covariance}).to_csv(prefix + "_PLS1_spatial_nulls.csv", index=False)
    gene_results.head(50).to_csv(prefix + "_Top50_positive_genes.csv", index=False)
    gene_results.sort_values("bootstrap_ratio").head(50).to_csv(prefix + "_Top50_negative_genes.csv", index=False)

    return summary, gene_results


# ============================================================
# MAIN
# ============================================================

def main():
    print("\n==========================================")
    print("SOFTWARE")
    print("==========================================")
    print("Python:", sys.version.split()[0])
    print("pandas:", pd.__version__)
    print("numpy:", np.__version__)
    print("scipy:", scipy.__version__)
    print("abagen:", abagen.__version__)
    print("brainspace:", importlib.metadata.version("brainspace"))

    # Load completed Step 1 outputs
    expression = pd.read_csv(EXPRESSION_FILE, index_col=0)
    regions = pd.read_csv(REGIONS_FILE)

    expression.index = expression.index.astype(int)
    regions["id"] = regions["id"].astype(int)

    # Remove the two DK83 parcels with no AHBA expression
    expression = expression.dropna(axis=0, how="all")
    regions = regions.set_index("id").loc[expression.index].reset_index()

    if not np.array_equal(expression.index.to_numpy(), regions["id"].to_numpy()):
        raise ValueError("Expression and phenotype regions are misaligned.")

    required = {"t_threat_simple", "t_deprivation_simple"}
    if not required.issubset(regions.columns):
        raise ValueError("Threat/Deprivation t-statistics are missing from the region file.")

    # Expression QC: only remove invalid / zero-variance genes
    x = expression.to_numpy(dtype=float)
    if np.any(~np.isfinite(x)):
        raise ValueError("Expression matrix contains non-finite values.")

    x_z, good_gene = standardize_genes(x)
    genes = expression.columns.to_numpy()[good_gene]

    threat = regions["t_threat_simple"].to_numpy(dtype=float)
    deprivation = regions["t_deprivation_simple"].to_numpy(dtype=float)

    print("\n==========================================")
    print("INPUT")
    print("==========================================")
    print("Regions analysed:", x_z.shape[0])
    print("Genes analysed:", x_z.shape[1])
    print("Threat-Deprivation regional t-map r:", round(np.corrcoef(threat, deprivation)[0, 1], 6))

    # Spatial weight matrix from observed DK83 parcel centroids
    print("\nComputing DK83 spatial weights...")
    centroids, spatial_weights = make_spatial_weights(regions["id"].to_numpy())

    centroid_table = regions[["id", "label", "hemisphere", "structure"]].copy()
    centroid_table[["x", "y", "z"]] = centroids
    centroid_table.to_csv(os.path.join(OUTDIR, "Aim3_observed_region_centroids.csv"), index=False)

    region_table = regions[["id", "label", "hemisphere", "structure", "region", "region_key"]].copy()

    # Primary PLS analyses
    threat_summary, threat_genes = run_analysis(
        "Threat", threat, x_z, genes, region_table, spatial_weights, SEED
    )

    deprivation_summary, deprivation_genes = run_analysis(
        "Deprivation", deprivation, x_z, genes, region_table, spatial_weights, SEED + 1
    )

    # Correct only the two primary PLS tests
    primary = pd.concat([threat_summary, deprivation_summary], ignore_index=True)
    primary["spatial_p_Holm"] = holm_adjust(primary["spatial_p"].to_numpy())
    primary.to_csv(os.path.join(OUTDIR, "Aim3_CTQ_PLS1_primary_results.csv"), index=False)

    # Compare Threat and Deprivation PLS gene profiles
    gene_compare = threat_genes[["gene", "bootstrap_ratio"]].merge(
        deprivation_genes[["gene", "bootstrap_ratio"]],
        on="gene",
        suffixes=("_threat", "_deprivation")
    )

    gene_profile_rho = gene_compare["bootstrap_ratio_threat"].corr(
        gene_compare["bootstrap_ratio_deprivation"], method="spearman"
    )

    gene_compare.to_csv(
        os.path.join(OUTDIR, "Aim3_Threat_Deprivation_PLS1_gene_comparison.csv"),
        index=False
    )

    pd.DataFrame({
        "regional_t_map_Pearson_r": [np.corrcoef(threat, deprivation)[0, 1]],
        "PLS1_gene_profile_Spearman_rho": [gene_profile_rho]
    }).to_csv(
        os.path.join(OUTDIR, "Aim3_Threat_Deprivation_PLS1_comparison_summary.csv"),
        index=False
    )

    print("\n==========================================")
    print("PRIMARY AIM 3 RESULTS")
    print("==========================================")
    print(primary.to_string(index=False))
    print("\nThreat-Deprivation PLS gene-profile rho:", round(gene_profile_rho, 6))
    print("\nResults saved to:", OUTDIR)


if __name__ == "__main__":
    main()
