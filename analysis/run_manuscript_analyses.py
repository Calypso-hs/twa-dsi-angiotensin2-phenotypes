"""
Command-line entry point reproducing the primary and secondary analyses reported in:
'Diastolic shock burden and angiotensin II response phenotypes in catecholamine-refractory
septic and vasodilatory shock: a secondary analysis of a prospective single-center observational cohort'.

NOTE: Patient-level CSV files are NOT included in this repository (GDPR / Ethics protocol 23050_OSS).
"""

import argparse
import csv
import math
import numpy as np

from statistical_estimators import (
    directed_auroc,
    fit_firth_logistic,
    fit_modified_poisson_sandwich,
    fit_overlap_weights,
    fit_tobit_right_censored,
    holm_bonferroni,
    norm_cdf,
    norm_ppf,
    rubins_rules,
)

COVS_10 = [
    "Age", "Male", "NED_T0", "Hours_Shock_Pre_T0",
    "SOFA_T0", "Lactate_T0", "pH_T0",
    "Vasopressin_T0", "Steroid_T0", "CRRT_Pre_T0_strict",
]


def run_objective_1(hemosphere_csv: str) -> None:
    with open(hemosphere_csv, "r", encoding="utf-8") as f:
        rows = [r for r in csv.DictReader(f) if int(float(r["In_Core_38"])) == 1]
    y = np.array([int(float(r["Event_28d"])) for r in rows], dtype=float)
    dsi24 = np.array([float(r["TWA_DSI_24h_No6hDeath"]) for r in rows], dtype=float)
    dia24 = np.array([float(r["TWA_DIA_24h_No6hDeath"]) for r in rows], dtype=float)
    sofa = np.array([float(r["SOFA_0"]) for r in rows], dtype=float)
    lac = np.array([float(r["Lactate_0"]) for r in rows], dtype=float)

    X_sofa = np.column_stack([np.ones(len(y)), dsi24 * 10.0, sofa])
    b1, c1, _ = fit_firth_logistic(X_sofa, y)
    X_sl = np.column_stack([np.ones(len(y)), dsi24 * 10.0, sofa, lac])
    b2, c2, _ = fit_firth_logistic(X_sl, y)

    print("=== Objective 1: Core HemoSphere Cohort (n = 38) ===")
    print(f"24-h TWA-DSI AUROC: {directed_auroc(y, dsi24):.3f} | 24-h TWA-DIA AUROC: {directed_auroc(y, -dia24):.3f}")
    print(f"OR per +0.10 adj. SOFA: {math.exp(b1[1]):.2f} | adj. SOFA + lactate: {math.exp(b2[1]):.2f}")


def run_objective_3(cohort_csv: str, seed: int = 20261127) -> None:
    np.random.seed(seed)
    with open(cohort_csv, "r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    tr = np.array([int(float(r["Treated"])) for r in rows], dtype=float)
    X_ps = np.array([[float(r[c]) for c in COVS_10] for r in rows], dtype=float)
    ow = fit_overlap_weights(X_ps, tr)

    # Exclude 22 administratively censored admissions with IPCW on uncensored cases
    uncens = np.array([int(float(r.get("Admin_Cens_28d", 0))) == 0 for r in rows])
    y28 = np.array([int(float(r["Death_28d"])) for r in rows], dtype=float)[uncens]
    tr_u = tr[uncens]
    w_u = ow[uncens]

    # Example: CRRT binary interaction & continuous NED interaction
    crrt_u = np.array([float(r["CRRT_Pre_T0_strict"]) for r in rows], dtype=float)[uncens]
    ned_u = np.array([float(r["NED_T0"]) for r in rows], dtype=float)[uncens] / 0.25

    X_crrt = np.column_stack([np.ones(len(y28)), tr_u, crrt_u, tr_u * crrt_u])
    b_c, cov_c = fit_modified_poisson_sandwich(X_crrt, y28, w_u)
    p_crrt = 2.0 * (1.0 - norm_cdf(abs(b_c[3]) / math.sqrt(cov_c[3, 3])))

    X_ned = np.column_stack([np.ones(len(y28)), tr_u, ned_u - np.median(ned_u), tr_u * (ned_u - np.median(ned_u))])
    b_n, cov_n = fit_modified_poisson_sandwich(X_ned, y28, w_u)
    p_ned = 2.0 * (1.0 - norm_cdf(abs(b_n[3]) / math.sqrt(cov_n[3, 3])))

    print("=== Objective 3: Overlap-Weighted Interactions ===")
    print(f"CRRT RRR: {math.exp(b_c[3]):.2f} (p = {p_crrt:.3f})")
    print(f"NED (+0.25) RRR: {math.exp(b_n[3]):.2f} (p = {p_ned:.3f})")


def main() -> None:
    parser = argparse.ArgumentParser(description="Reproduce TWA-DSI & Angiotensin II phenotype analyses.")
    parser.add_argument("--cohort-csv", required=True, help="Path to pseudonymized 508-patient cohort CSV")
    parser.add_argument("--hemosphere-csv", required=True, help="Path to pseudonymized HemoSphere CSV")
    parser.add_argument("--seed", type=int, default=20261127, help="Random seed (default: 20261127)")
    args = parser.parse_args()
    run_objective_1(args.hemosphere_csv)
    run_objective_3(args.cohort_csv, seed=args.seed)


if __name__ == "__main__":
    main()
