"""
Unblinding runner for LEADS.md #49 (executed ONLY after FREEZE.md is committed
to git and all pre-unblinding control swarm gates pass).

Scores the verified official MOT 2018 MH370 debris catalog across:
  - Tier 1 (N=18: Confirmed + Almost certain + Highly Likely)
  - Tier 2 (N=20: Tier 1 + Likely)
  - Tier 3 (N=27: Full official MOT Table 2.6A catalog)
  - Equivalent circular diameter L_eq = sqrt(L_max * W) sensitivity subset
  - +/-15% log-normal measurement-error propagation on photo-scaled items
  - 2D selection-bias sensitivity grid over (L50, beta_drift) for Model B
  - Full Leave-One-Item-Out (LOIO) stability for Model C (and Model B!)
"""

from __future__ import annotations

import csv
import json
import math
import os
from typing import Dict, List, Tuple

import numpy as np

from src.models import (
    PrecomputedModelB,
    ReferenceClassDiscriminant,
    run_model_a,
    run_model_b,
)


def load_catalog(csv_path: str = "data/mh370_debris_catalog.csv") -> List[Dict]:
    rows = []
    with open(csv_path, newline="") as f:
        for r in csv.DictReader(f):
            rows.append({
                "item_id": int(r["item_id"]),
                "part_name": r["part_name"],
                "official_status": r["official_status"],
                "tier": int(r["tier"]),
                "material": r["material"],
                "length_max_cm": float(r["length_max_cm"]),
                "width_cm": float(r["width_cm"]) if r["width_cm"] else float("nan"),
                "weight_kg": float(r["weight_kg"]) if r["weight_kg"] else float("nan"),
                "dim_source": r["dim_source"],
                "appendix_ref": r["appendix_ref"],
            })
    return rows


def score_tier(
    items: List[Dict],
    model_c: ReferenceClassDiscriminant,
    n_draws_b: int = 4096,
    n_boot_a: int = 1000,
    seed: int = 20261213,
) -> Dict:
    L = np.array([it["length_max_cm"] for it in items], dtype=float)
    is_photo = np.array([it["dim_source"] != "verbatim_text" for it in items], dtype=bool)

    # Model A: fixed xmin=20 cm AND CSN auto xmin
    res_a_fixed = run_model_a(L, fixed_xmin=20.0, n_bootstrap=n_boot_a, seed=seed)
    res_a_auto = run_model_a(L, fixed_xmin=None, n_bootstrap=n_boot_a, seed=seed + 1)

    # Model B: full marginalized Bayes Factors
    pb = PrecomputedModelB(n_draws=n_draws_b, seed=seed + 2)
    res_b = pb.score(L)

    # Model B Leave-One-Item-Out stability
    b_loio_vals = []
    for i in range(len(L)):
        sub = np.delete(L, i)
        b_loio_vals.append(pb.score(sub)["log10_BF_12"])
    b_loio_arr = np.asarray(b_loio_vals, dtype=float)
    most_influential_idx = int(np.argmax(np.abs(b_loio_arr - res_b["log10_BF_12"])))

    # Model C: Reference-class discriminant + LOIO
    res_c = model_c.score(L)
    res_c_loio = model_c.loio_robustness(L)

    # Measurement-error propagation (+/-15% log-normal on photo-scaled items, 200 reps)
    rng = np.random.default_rng(seed + 99)
    mc_bf12 = []
    mc_alpha_tpl = []
    mc_c_lo = []
    for _ in range(200):
        noise = np.ones_like(L)
        noise[is_photo] = np.exp(rng.normal(0.0, 0.15, size=int(np.sum(is_photo))))
        Lp = L * noise
        mc_bf12.append(pb.score(Lp)["log10_BF_12"])
        mc_alpha_tpl.append(run_model_a(Lp, fixed_xmin=20.0, n_bootstrap=0, seed=1)["alpha_trunc_pl"])
        mc_c_lo.append(model_c.score(Lp)["log_odds_dive_vs_ditch"])

    return {
        "n_items": int(len(L)),
        "summary_stats_cm": {
            "min": round(float(np.min(L)), 2),
            "q25": round(float(np.percentile(L, 25)), 2),
            "median": round(float(np.median(L)), 2),
            "mean": round(float(np.mean(L)), 2),
            "q75": round(float(np.percentile(L, 75)), 2),
            "max": round(float(np.max(L)), 2),
            "n_ge_100cm": int(np.sum(L >= 100.0)),
            "n_verbatim_text": int(np.sum(~is_photo)),
            "n_photo_scaled": int(np.sum(is_photo)),
        },
        "Model_A_fixed_xmin20": res_a_fixed,
        "Model_A_csn_auto_xmin": res_a_auto,
        "Model_B_bayesian": res_b,
        "Model_B_loio": {
            "log10_BF12_min": round(float(np.min(b_loio_arr)), 4),
            "log10_BF12_max": round(float(np.max(b_loio_arr)), 4),
            "log10_BF12_sd": round(float(np.std(b_loio_arr, ddof=1)), 4),
            "most_influential_item_id": int(items[most_influential_idx]["item_id"]),
            "most_influential_part": items[most_influential_idx]["part_name"],
            "log10_BF12_without_most_influential": round(float(b_loio_arr[most_influential_idx]), 4),
        },
        "Model_C_reference_class": res_c,
        "Model_C_loio": res_c_loio,
        "measurement_error_mc_200": {
            "Model_B_log10_BF12_p05": round(float(np.percentile(mc_bf12, 5)), 4),
            "Model_B_log10_BF12_median": round(float(np.median(mc_bf12)), 4),
            "Model_B_log10_BF12_p95": round(float(np.percentile(mc_bf12, 95)), 4),
            "Model_A_alpha_tpl_p05": round(float(np.percentile(mc_alpha_tpl, 5)), 4),
            "Model_A_alpha_tpl_p95": round(float(np.percentile(mc_alpha_tpl, 95)), 4),
            "Model_C_log_odds_p05": round(float(np.percentile(mc_c_lo, 5)), 4),
            "Model_C_log_odds_p95": round(float(np.percentile(mc_c_lo, 95)), 4),
        },
    }


def selection_sensitivity_surface(lengths_cm: np.ndarray, seed: int = 777) -> List[Dict]:
    """2D grid of Model B log10_BF_12 across fixed (L50_cm, beta_drift) values."""
    grid = []
    for L50 in (15.0, 25.0, 35.0, 45.0):
        for beta in (0.0, 0.25, 0.50, 0.75):
            res = run_model_b(
                lengths_cm,
                n_draws=2048,
                seed=seed,
                fixed_sel=(L50, 8.0, 12.0, beta),
            )
            grid.append({
                "L50_cm": L50,
                "beta_drift": beta,
                "log10_BF_12": round(res["log10_BF_12"], 4),
                "P_H1_dive": round(res["P_H1_dive"], 4),
                "P_H2_ditching": round(res["P_H2_ditching"], 4),
                "P_H3_breakup": round(res["P_H3_breakup"], 4),
                "alpha_bma": round(res["alpha_bma"], 4),
            })
    return grid


def run_unblinding(
    catalog_path: str = "data/mh370_debris_catalog.csv",
    output_path: str = "results/unblinded_mh370_results.json",
) -> Dict:
    rows = load_catalog(catalog_path)
    tier1 = [r for r in rows if r["tier"] <= 1]
    tier2 = [r for r in rows if r["tier"] <= 2]
    tier3 = rows

    model_c = ReferenceClassDiscriminant(shrinkage=0.15).fit_reference_classes(
        n_per_class=1000, n_range=(18, 35), seed=2026
    )

    res_t1 = score_tier(tier1, model_c, n_draws_b=4096, n_boot_a=1000, seed=20261213)
    res_t2 = score_tier(tier2, model_c, n_draws_b=4096, n_boot_a=1000, seed=20261214)
    res_t3 = score_tier(tier3, model_c, n_draws_b=4096, n_boot_a=1000, seed=20261215)

    # Equivalent circular diameter L_eq = sqrt(L_max * W) sensitivity on Tier 1 items with width
    t1_leq = [
        math.sqrt(r["length_max_cm"] * r["width_cm"])
        for r in tier1
        if np.isfinite(r["width_cm"])
    ]
    L_eq_arr = np.asarray(t1_leq, dtype=float)
    res_leq = {
        "n_items_with_width": int(len(L_eq_arr)),
        "Model_A_fixed_xmin20": run_model_a(L_eq_arr, fixed_xmin=20.0, n_bootstrap=500, seed=55),
        "Model_B_bayesian": run_model_b(L_eq_arr, n_draws=4096, seed=56),
        "Model_C_reference_class": model_c.score(L_eq_arr),
    }

    # 2D selection-bias sensitivity surface on Tier 1 primary data
    L_t1 = np.array([r["length_max_cm"] for r in tier1], dtype=float)
    sens_grid = selection_sensitivity_surface(L_t1, seed=777)

    # Verbatim-text-only sensitivity (11 items across all tiers with exact text measurements)
    L_verb = np.array([r["length_max_cm"] for r in rows if r["dim_source"] == "verbatim_text"], dtype=float)
    res_verb = {
        "n_items": int(len(L_verb)),
        "Model_A_fixed_xmin20": run_model_a(L_verb, fixed_xmin=20.0, n_bootstrap=500, seed=88),
        "Model_B_bayesian": run_model_b(L_verb, n_draws=4096, seed=89),
        "Model_C_reference_class": model_c.score(L_verb),
    }

    # Material breakdown check
    n_composite_honeycomb = sum(1 for r in rows if "honeycomb" in r["material"].lower())
    n_solid_metal = sum(1 for r in rows if r["material"].lower() in ("aluminum", "steel", "titanium", "metal"))

    out = {
        "material_selection_audit": {
            "total_catalog_items": len(rows),
            "composite_honeycomb_count": n_composite_honeycomb,
            "thermoplastic_buoyant_count": len(rows) - n_composite_honeycomb - n_solid_metal,
            "solid_metal_count": n_solid_metal,
        },
        "Tier1_Confirmed_AlmostCertain_HighlyLikely": res_t1,
        "Tier2_Including_Likely": res_t2,
        "Tier3_All_27_MOT_Items": res_t3,
        "Sensitivity_Equivalent_Diameter_Tier1": res_leq,
        "Sensitivity_Verbatim_Text_Only": res_verb,
        "Selection_Sensitivity_Surface_Tier1": sens_grid,
    }

    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, "w") as f:
        json.dump(out, f, indent=2)
    return out


if __name__ == "__main__":
    res = run_unblinding()
    print("UNBLINDING_COMPLETE")
    for k in (
        "Tier1_Confirmed_AlmostCertain_HighlyLikely",
        "Tier2_Including_Likely",
        "Tier3_All_27_MOT_Items",
    ):
        t = res[k]
        print(
            f"{k} (N={t['n_items']}): "
            f"A_alpha_tpl={t['Model_A_fixed_xmin20']['alpha_trunc_pl']:.3f}, "
            f"B_log10_BF12={t['Model_B_bayesian']['log10_BF_12']:.3f} "
            f"(P_dive={t['Model_B_bayesian']['P_H1_dive']:.3f}, "
            f"P_ditch={t['Model_B_bayesian']['P_H2_ditching']:.3f}, "
            f"P_breakup={t['Model_B_bayesian']['P_H3_breakup']:.3f}), "
            f"C_log_odds12={t['Model_C_reference_class']['log_odds_dive_vs_ditch']:.3f}"
        )
