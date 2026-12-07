#!/usr/bin/env python3

# ============================================================
# AIM 3 - STEP 3
# THREAT PLS1 FULL-RANK GENE-SET ENRICHMENT
#
# No gseapy required.
#
# Uses:
#   - completed Threat PLS1 bootstrap-ratio ranking
#   - Enrichr gene-set libraries downloaded directly as GMT
#
# Primary pathway libraries:
#   GO_Biological_Process_2025
#   Reactome_Pathways_2024
#
# Exploratory cell-type library:
#   CellMarker_2024
#
# Test:
#   Competitive full-ranking Mann-Whitney enrichment.
#
# Effect:
#   rank_biserial > 0  -> shifted toward positive Threat PLS1 weights
#   rank_biserial < 0  -> shifted toward negative Threat PLS1 weights
#
# Multiple testing:
#   BH-FDR separately within each library.
#   Global BH-FDR also saved as a sensitivity result.
#
# DOES NOT rerun abagen or PLS.
# ============================================================

import os
import sys
import platform
import importlib.metadata
from urllib.parse import urlencode

import numpy as np
import pandas as pd
import requests
from scipy.stats import mannwhitneyu


# ============================================================
# SETTINGS
# ============================================================

BASE = "/Users/michaelconnaughton/Desktop/Active_Projects/IMAGEN_PACNI_AHBA"

INPUT_DIR = os.path.join(BASE, "Aim3_PLS_results")
OUTDIR = os.path.join(BASE, "Aim3_Enrichment_results")
CACHE_DIR = os.path.join(OUTDIR, "gene_set_libraries")

RANKING_FILE = os.path.join(
    INPUT_DIR,
    "Aim3_Threat_PLS1_gene_ranking.csv"
)

PRIMARY_RESULTS_FILE = os.path.join(
    INPUT_DIR,
    "Aim3_CTQ_PLS1_primary_results.csv"
)

MIN_SIZE = 15
MAX_SIZE = 500
FDR_THRESHOLD = 0.05

ENRICHR_BASE = "https://maayanlab.cloud/Enrichr"

LIBRARIES = {
    "GO_Biological_Process_2025": "pathway",
    "Reactome_Pathways_2024": "pathway",
    "CellMarker_2024": "cell_type_exploratory",
}

os.makedirs(OUTDIR, exist_ok=True)
os.makedirs(CACHE_DIR, exist_ok=True)


# ============================================================
# HELPERS
# ============================================================

def package_version(name):
    try:
        return importlib.metadata.version(name)
    except Exception:
        return "unknown"


def bh_fdr(p_values):
    p = np.asarray(p_values, dtype=float)

    q = np.full(p.shape, np.nan, dtype=float)

    valid = np.isfinite(p)
    pv = p[valid]

    if len(pv) == 0:
        return q

    order = np.argsort(pv)
    ranked = pv[order]

    m = len(ranked)

    adjusted = ranked * m / np.arange(1, m + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0, 1)

    restored = np.empty(m, dtype=float)
    restored[order] = adjusted

    q[valid] = restored

    return q


def download_library(library):

    cache_file = os.path.join(
        CACHE_DIR,
        f"{library}.gmt"
    )

    if os.path.exists(cache_file) and os.path.getsize(cache_file) > 0:
        print("Using cached library:", library)
        return cache_file

    params = urlencode({
        "mode": "text",
        "libraryName": library
    })

    url = f"{ENRICHR_BASE}/geneSetLibrary?{params}"

    print("Downloading library:", library)

    response = requests.get(
        url,
        timeout=120
    )

    response.raise_for_status()

    text = response.text.strip()

    if not text:
        raise RuntimeError(
            f"Downloaded library is empty: {library}"
        )

    with open(cache_file, "w", encoding="utf-8") as f:
        f.write(text)
        f.write("\n")

    return cache_file


def parse_gmt(path):

    gene_sets = {}

    with open(path, "r", encoding="utf-8") as f:

        for line in f:

            parts = line.rstrip("\n").split("\t")

            if len(parts) < 3:
                continue

            term = parts[0].strip()

            genes = []

            for item in parts[2:]:

                symbol = item.split(",")[0].strip().upper()

                if symbol:
                    genes.append(symbol)

            genes = sorted(set(genes))

            if term and genes:
                gene_sets[term] = genes

    return gene_sets


def load_threat_ranking():

    if not os.path.exists(RANKING_FILE):

        raise FileNotFoundError(
            "Threat PLS1 ranking file not found:\n"
            f"{RANKING_FILE}"
        )

    ranking = pd.read_csv(RANKING_FILE)

    required = {
        "gene",
        "bootstrap_ratio"
    }

    missing = required.difference(
        ranking.columns
    )

    if missing:

        raise ValueError(
            f"Missing required columns: {sorted(missing)}\n"
            f"Available columns: {list(ranking.columns)}"
        )

    ranking = ranking[
        ["gene", "bootstrap_ratio"]
    ].copy()

    ranking["gene"] = (
        ranking["gene"]
        .astype(str)
        .str.strip()
        .str.upper()
    )

    ranking["bootstrap_ratio"] = pd.to_numeric(
        ranking["bootstrap_ratio"],
        errors="coerce"
    )

    ranking = ranking.loc[
        ranking["gene"].ne("")
        & ranking["bootstrap_ratio"].notna()
        & np.isfinite(ranking["bootstrap_ratio"])
    ].copy()

    if ranking["gene"].duplicated().any():

        print(
            "Duplicate symbols found after case normalization; "
            "averaging bootstrap ratios."
        )

        ranking = (
            ranking
            .groupby("gene", as_index=False)["bootstrap_ratio"]
            .mean()
        )

    ranking = (
        ranking
        .sort_values(
            "bootstrap_ratio",
            ascending=False
        )
        .reset_index(drop=True)
    )

    return ranking


def run_library_test(
    ranking,
    library,
    category
):

    gmt_file = download_library(
        library
    )

    gene_sets = parse_gmt(
        gmt_file
    )

    genes = ranking["gene"].to_numpy()
    scores = ranking["bootstrap_ratio"].to_numpy(
        dtype=float
    )

    gene_to_index = {
        gene: i
        for i, gene in enumerate(genes)
    }

    universe = set(
        gene_to_index
    )

    rows = []

    for term, members in gene_sets.items():

        matched = sorted(
            universe.intersection(members)
        )

        n_set = len(matched)

        if n_set < MIN_SIZE:
            continue

        if n_set > MAX_SIZE:
            continue

        idx = np.fromiter(
            (
                gene_to_index[g]
                for g in matched
            ),
            dtype=int,
            count=n_set
        )

        mask = np.ones(
            len(genes),
            dtype=bool
        )

        mask[idx] = False

        in_set = scores[idx]
        out_set = scores[mask]

        test = mannwhitneyu(
            in_set,
            out_set,
            alternative="two-sided",
            method="asymptotic"
        )

        u = float(
            test.statistic
        )

        p = float(
            test.pvalue
        )

        auc = (
            u
            / (
                len(in_set)
                * len(out_set)
            )
        )

        rank_biserial = (
            2.0 * auc
            - 1.0
        )

        rows.append({
            "library": library,
            "category": category,
            "term": term,
            "n_genes_set_in_ranking": n_set,
            "rank_biserial": rank_biserial,
            "mean_bootstrap_ratio_set": float(
                np.mean(in_set)
            ),
            "median_bootstrap_ratio_set": float(
                np.median(in_set)
            ),
            "U": u,
            "p": p,
            "matched_genes": ";".join(
                matched
            ),
        })

    results = pd.DataFrame(
        rows
    )

    if len(results) == 0:
        return results

    results["FDR_library"] = bh_fdr(
        results["p"].to_numpy()
    )

    results["direction"] = np.where(
        results["rank_biserial"] > 0,
        "positive",
        np.where(
            results["rank_biserial"] < 0,
            "negative",
            "zero"
        )
    )

    results["FDR_library_lt_0.05"] = (
        results["FDR_library"]
        < FDR_THRESHOLD
    )

    results = (
        results
        .sort_values(
            [
                "FDR_library",
                "p",
                "rank_biserial"
            ],
            ascending=[
                True,
                True,
                False
            ]
        )
        .reset_index(drop=True)
    )

    return results


def print_library_summary(
    results,
    library
):

    print("\n" + "=" * 55)
    print(library)
    print("=" * 55)

    if len(results) == 0:

        print("No eligible gene sets.")

        return

    sig = results.loc[
        results["FDR_library_lt_0.05"]
    ]

    print(
        "Gene sets tested:",
        len(results)
    )

    print(
        "FDR < .05:",
        len(sig)
    )

    print(
        "Positive FDR < .05:",
        int(
            (
                sig["rank_biserial"]
                > 0
            ).sum()
        )
    )

    print(
        "Negative FDR < .05:",
        int(
            (
                sig["rank_biserial"]
                < 0
            ).sum()
        )
    )

    if len(sig) == 0:

        print(
            "\nNo FDR-significant terms."
        )

        return

    positive = (
        sig.loc[
            sig["rank_biserial"] > 0
        ]
        .sort_values(
            [
                "FDR_library",
                "rank_biserial"
            ],
            ascending=[
                True,
                False
            ]
        )
        .head(10)
    )

    negative = (
        sig.loc[
            sig["rank_biserial"] < 0
        ]
        .sort_values(
            [
                "FDR_library",
                "rank_biserial"
            ],
            ascending=[
                True,
                True
            ]
        )
        .head(10)
    )

    if len(positive):

        print(
            "\nTop positive terms:"
        )

        print(
            positive[
                [
                    "term",
                    "n_genes_set_in_ranking",
                    "rank_biserial",
                    "p",
                    "FDR_library"
                ]
            ]
            .to_string(
                index=False
            )
        )

    if len(negative):

        print(
            "\nTop negative terms:"
        )

        print(
            negative[
                [
                    "term",
                    "n_genes_set_in_ranking",
                    "rank_biserial",
                    "p",
                    "FDR_library"
                ]
            ]
            .to_string(
                index=False
            )
        )


# ============================================================
# MAIN
# ============================================================

def main():

    print(
        "\n" + "=" * 55
    )

    print(
        "SOFTWARE"
    )

    print(
        "=" * 55
    )

    print(
        "Python:",
        sys.version.split()[0]
    )

    print(
        "Platform:",
        platform.machine()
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
        package_version("scipy")
    )

    print(
        "requests:",
        package_version("requests")
    )

    # --------------------------------------------------------
    # Confirm Threat PLS1 primary result
    # --------------------------------------------------------

    if os.path.exists(
        PRIMARY_RESULTS_FILE
    ):

        primary = pd.read_csv(
            PRIMARY_RESULTS_FILE
        )

        if "phenotype" in primary.columns:

            threat = primary.loc[
                primary["phenotype"]
                .astype(str)
                .str.lower()
                == "threat"
            ]

            if len(threat) == 1:

                row = threat.iloc[0]

                print(
                    "\n" + "=" * 55
                )

                print(
                    "PRIMARY THREAT PLS1 RESULT"
                )

                print(
                    "=" * 55
                )

                for col in [
                    "PLS1_r",
                    "PLS1_r2",
                    "spatial_p",
                    "spatial_p_Holm"
                ]:

                    if col in row.index:

                        print(
                            f"{col}:",
                            row[col]
                        )

    # --------------------------------------------------------
    # Load ranking
    # --------------------------------------------------------

    ranking = load_threat_ranking()

    print(
        "\n" + "=" * 55
    )

    print(
        "THREAT GENE RANKING"
    )

    print(
        "=" * 55
    )

    print(
        "Genes analysed:",
        len(ranking)
    )

    print(
        "Highest:",
        ranking.iloc[0]["gene"],
        ranking.iloc[0]["bootstrap_ratio"]
    )

    print(
        "Lowest:",
        ranking.iloc[-1]["gene"],
        ranking.iloc[-1]["bootstrap_ratio"]
    )

    ranking.to_csv(
        os.path.join(
            OUTDIR,
            "Aim3_Threat_PLS1_full_rank_used.csv"
        ),
        index=False
    )

    # --------------------------------------------------------
    # Enrichment
    # --------------------------------------------------------

    all_results = []

    for library, category in LIBRARIES.items():

        print(
            "\n" + "=" * 55
        )

        print(
            f"RUNNING: {library}"
        )

        print(
            "=" * 55
        )

        try:

            results = run_library_test(
                ranking,
                library,
                category
            )

        except requests.RequestException as exc:

            raise RuntimeError(
                f"Could not download {library} from Enrichr.\n"
                "Check internet access and rerun."
            ) from exc

        if len(results) == 0:

            print(
                "No eligible gene sets after size filtering."
            )

            continue

        all_results.append(
            results
        )

        safe = (
            library
            .replace(" ", "_")
            .replace("/", "_")
        )

        results.to_csv(
            os.path.join(
                OUTDIR,
                f"Aim3_Threat_rank_enrichment_{safe}_all.csv"
            ),
            index=False
        )

        results.loc[
            results["FDR_library_lt_0.05"]
        ].to_csv(
            os.path.join(
                OUTDIR,
                f"Aim3_Threat_rank_enrichment_{safe}_FDR05.csv"
            ),
            index=False
        )

        print_library_summary(
            results,
            library
        )

    # --------------------------------------------------------
    # Combined outputs
    # --------------------------------------------------------

    if not all_results:

        raise RuntimeError(
            "No enrichment results were produced."
        )

    combined = pd.concat(
        all_results,
        ignore_index=True
    )

    combined["FDR_global"] = bh_fdr(
        combined["p"].to_numpy()
    )

    combined["FDR_global_lt_0.05"] = (
        combined["FDR_global"]
        < FDR_THRESHOLD
    )

    combined = (
        combined
        .sort_values(
            [
                "category",
                "FDR_library",
                "p"
            ],
            ascending=[
                True,
                True,
                True
            ]
        )
        .reset_index(drop=True)
    )

    combined.to_csv(
        os.path.join(
            OUTDIR,
            "Aim3_Threat_rank_enrichment_ALL.csv"
        ),
        index=False
    )

    # --------------------------------------------------------
    # Pathway outputs
    # --------------------------------------------------------

    pathways = combined.loc[
        combined["category"]
        == "pathway"
    ].copy()

    pathway_sig = pathways.loc[
        pathways["FDR_library_lt_0.05"]
    ].copy()

    pathway_sig.to_csv(
        os.path.join(
            OUTDIR,
            "Aim3_Threat_Pathways_FDR05.csv"
        ),
        index=False
    )

    # --------------------------------------------------------
    # Cell-type outputs
    # --------------------------------------------------------

    cells = combined.loc[
        combined["category"]
        == "cell_type_exploratory"
    ].copy()

    cell_sig = cells.loc[
        cells["FDR_library_lt_0.05"]
    ].copy()

    cell_sig.to_csv(
        os.path.join(
            OUTDIR,
            "Aim3_Threat_CellTypes_exploratory_FDR05.csv"
        ),
        index=False
    )

    # --------------------------------------------------------
    # Summary
    # --------------------------------------------------------

    summary_rows = []

    for library, category in LIBRARIES.items():

        x = combined.loc[
            combined["library"]
            == library
        ]

        sig = x.loc[
            x["FDR_library_lt_0.05"]
        ]

        summary_rows.append({
            "library": library,
            "category": category,
            "gene_sets_tested": len(x),
            "FDR_library_lt_0.05_total": len(sig),
            "FDR_library_lt_0.05_positive":
                int(
                    (
                        sig["rank_biserial"]
                        > 0
                    ).sum()
                ),
            "FDR_library_lt_0.05_negative":
                int(
                    (
                        sig["rank_biserial"]
                        < 0
                    ).sum()
                ),
            "FDR_global_lt_0.05_total":
                int(
                    x["FDR_global_lt_0.05"]
                    .sum()
                ),
        })

    summary = pd.DataFrame(
        summary_rows
    )

    summary.to_csv(
        os.path.join(
            OUTDIR,
            "Aim3_Threat_rank_enrichment_summary.csv"
        ),
        index=False
    )

    # --------------------------------------------------------
    # Final terminal summary
    # --------------------------------------------------------

    print(
        "\n" + "=" * 55
    )

    print(
        "AIM 3 ENRICHMENT COMPLETE"
    )

    print(
        "=" * 55
    )

    print(
        "\nSummary:"
    )

    print(
        summary.to_string(
            index=False
        )
    )

    print(
        "\nPrimary pathway terms with library-level FDR < .05:",
        len(pathway_sig)
    )

    print(
        "Exploratory cell-type terms with library-level FDR < .05:",
        len(cell_sig)
    )

    print(
        "\nResults saved to:"
    )

    print(
        OUTDIR
    )


if __name__ == "__main__":
    main()
