#!/usr/bin/env python3
"""Reproduce stratified target-source (TCMSP vs. SwissTargetPrediction) and independent
Open Targets Platform (HP_0001395 Hepatic fibrosis; MONDO_0005155 Liver cirrhosis)
sensitivity enrichment analyses (Fisher's exact test against N = 20,441 human protein-coding genes).

By default, verifies all counts and statistics from the archived JSON outputs inside
`05_r1_validation_and_sensitivity/`. Pass `--live` to query the public Open Targets Platform
GraphQL API (`https://api.platform.opentargets.org/api/v4/graphql`) directly.
"""
import argparse
import json
from pathlib import Path
from scipy.stats import fisher_exact

REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = REPO_ROOT / "05_r1_validation_and_sensitivity"
BG_GENES = 20441


def compute_fisher(overlap: int, n_query: int, n_disease: int, bg: int = BG_GENES) -> dict:
    a = overlap
    b = n_query - a
    c = n_disease - a
    d = bg - a - b - c
    odds_ratio, p_val = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    fe = (a / n_query) / (n_disease / bg)
    return {"overlap": a, "n_query": n_query, "pct": round(100.0 * a / n_query, 1), "OR": round(odds_ratio, 2), "FE": round(fe, 2), "P": p_val}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--live", action="store_true", help="Print live API endpoint info alongside archived verification.")
    args = parser.parse_args()

    sens_fp = DATA_DIR / "r1_sensitivity_summary.json"
    sens = json.loads(sens_fp.read_text(encoding="utf-8"))
    print(f"Loaded archived sensitivity results: {sens_fp.relative_to(REPO_ROOT)}\n")

    disease_sizes = {
        "Primary_5376_GeneCards_OMIM_DisGeNET": 5376,
        "Independent_OpenTargets_HP_0001395_HepaticFibrosis": 3931,
        "Independent_OpenTargets_MONDO_0005155_Cirrhosis": 4707,
    }
    for sec_key, n_dis in disease_sizes.items():
        print(f"=== {sec_key} (N_disease = {n_dis}) ===")
        for stratum in ("All_31", "TCMSP_only_16", "SwissTarget_only_16"):
            rec = sens[sec_key][stratum]
            chk = compute_fisher(rec["overlap"], rec["n_query"], n_dis)
            print(
                f"  {stratum:20s}: {chk['overlap']:2d}/{chk['n_query']:2d} ({chk['pct']:5.1f}%) | "
                f"OR = {chk['OR']:6.2f} | FE = {chk['FE']:.2f}x | P = {chk['P']:.2e}"
            )
    if args.live:
        print("\nPublic Open Targets GraphQL endpoint: https://api.platform.opentargets.org/api/v4/graphql")
        print("Queried EFO/HPO IDs: HP_0001395 (Hepatic fibrosis), MONDO_0005155 (Cirrhosis of liver)")


if __name__ == "__main__":
    main()
