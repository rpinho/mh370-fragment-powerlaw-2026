"""
Pre-unblinding synthetic injection & null control swarm (SWARM_IT_RULES.md).

Runs:
  1. 2,400 planted binary discrimination catalogs (1,200 high-energy dive +
     1,200 controlled ditching) + 600 altitude-breakup catalogs = 3,000 planted
     synthetic catalogs with realistic N in [20, 35] and randomized buoyancy,
     perimeter waterlogging, biofouling drift, and beach-finder censoring.
  2. 2,000+ null / confounding controls:
     - 1,000 intermediate/neutral-source nulls (testing FPR at |log10 BF_12| >= 1.0)
     - 1,000 extreme-selection confounding nulls (testing spoofing resistance)
     - 1,000 label-scrambled permutation nulls (verifying AUC ~ 0.50)

Scores all 3 independent models (Model A, Model B, Model C) in parallel.
"""

from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from typing import Dict, List, Tuple

import numpy as np

from src.models import (
    PrecomputedModelB,
    ReferenceClassDiscriminant,
    SelectionPrior,
    fit_truncated_powerlaw,
    sample_filtered_fragments,
)


def _roc_auc(y_true: np.ndarray, scores: np.ndarray) -> float:
    """Exact Mann-Whitney U ROC-AUC without external sklearn dependency."""
    y = np.asarray(y_true, dtype=int)
    s = np.asarray(scores, dtype=float)
    mask = np.isfinite(s)
    y, s = y[mask], s[mask]
    pos = s[y == 1]
    neg = s[y == 0]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    # Vectorized rank-based AUC
    order = np.argsort(s)
    ranks = np.empty_like(order, dtype=float)
    ranks[order] = np.arange(1, len(s) + 1, dtype=float)
    # Handle ties via average rank
    _, inv, counts = np.unique(s, return_inverse=True, return_counts=True)
    if np.any(counts > 1):
        sum_ranks = np.bincount(inv, weights=ranks)
        ranks = (sum_ranks / counts)[inv]
    u = float(np.sum(ranks[y == 1])) - len(pos) * (len(pos) + 1) / 2.0
    return u / (len(pos) * len(neg))


def _worker_eval_chunk(args: Tuple) -> List[Dict[str, float]]:
    chunk_items, model_b, model_c = args
    out = []
    for item in chunk_items:
        L = item["L"]
        alpha_tpl, _ = fit_truncated_powerlaw(L, xmin=20.0)
        if not np.isfinite(alpha_tpl):
            alpha_tpl, _ = fit_truncated_powerlaw(L, xmin=float(np.min(L)))
        res_b = model_b.score(L)
        res_c = model_c.score(L)
        out.append({
            "kind": item["kind"],
            "n_items": len(L),
            "true_alpha": item["true_alpha"],
            "true_Lc": item["true_Lc"],
            "true_L50": item["true_L50"],
            "true_beta": item["true_beta"],
            "A_alpha_tpl": float(alpha_tpl),
            "B_log10_BF12": res_b["log10_BF_12"],
            "B_P_H1": res_b["P_H1_dive"],
            "B_P_H2": res_b["P_H2_ditching"],
            "B_P_H3": res_b["P_H3_breakup"],
            "B_alpha_bma": res_b["alpha_bma"],
            "C_log_odds_12": res_c["log_odds_dive_vs_ditch"],
            "C_P_C1": res_c["P_C1_dive"],
            "C_P_C2": res_c["P_C2_ditching"],
            "C_P_C3": res_c["P_C3_breakup"],
        })
    return out


def generate_swarm_tasks(
    n_dive: int = 1200,
    n_ditch: int = 1200,
    n_breakup: int = 600,
    n_null_neutral: int = 1000,
    n_null_confound: int = 1000,
    seed: int = 20261213,
) -> List[Dict]:
    rng = np.random.default_rng(seed)
    sel = SelectionPrior()
    tasks = []
    idx = 0

    def _draw_sel(extreme: bool = False) -> Tuple[float, float, float, float]:
        if not extreme:
            L50 = float(np.clip(np.exp(rng.normal(sel.log_L50_mean, sel.log_L50_sd)), 5.0, 100.0))
            s_det = float(np.clip(np.exp(rng.normal(sel.log_sdet_mean, sel.log_sdet_sd)), 2.0, 40.0))
            L_w = float(np.clip(np.exp(rng.normal(sel.log_Lw_mean, sel.log_Lw_sd)), 1.0, 60.0))
            beta = float(np.clip(rng.normal(sel.beta_drift_mean, sel.beta_drift_sd), -0.5, 1.5))
        else:
            L50 = float(rng.uniform(10.0, 60.0))
            s_det = float(rng.uniform(4.0, 18.0))
            L_w = float(rng.uniform(3.0, 35.0))
            beta = float(rng.uniform(-0.3, 1.0))
        return L50, s_det, L_w, beta

    # 1. Planted High-Energy Dive
    for _ in range(n_dive):
        n_items = int(rng.integers(20, 36))
        alpha = float(np.clip(rng.normal(2.40, 0.35), 1.5, 4.0))
        Lc = float(np.clip(np.exp(rng.normal(math.log(90.0), 0.35)), 30.0, 350.0))
        L50, s_det, L_w, beta = _draw_sel(False)
        L = sample_filtered_fragments(n_items, alpha, Lc, L50, s_det, L_w, beta, rng)
        tasks.append({"kind": "dive", "L": L, "true_alpha": alpha, "true_Lc": Lc, "true_L50": L50, "true_beta": beta, "seed": idx})
        idx += 1

    # 2. Planted Controlled Ditching
    for _ in range(n_ditch):
        n_items = int(rng.integers(20, 36))
        alpha = float(np.clip(rng.normal(1.30, 0.35), 0.4, 2.2))
        Lc = float(np.clip(np.exp(rng.normal(math.log(240.0), 0.35)), 80.0, 1200.0))
        L50, s_det, L_w, beta = _draw_sel(False)
        L = sample_filtered_fragments(n_items, alpha, Lc, L50, s_det, L_w, beta, rng)
        tasks.append({"kind": "ditching", "L": L, "true_alpha": alpha, "true_Lc": Lc, "true_L50": L50, "true_beta": beta, "seed": idx})
        idx += 1

    # 3. Planted Altitude Breakup
    for _ in range(n_breakup):
        n_items = int(rng.integers(20, 36))
        alpha = float(np.clip(rng.normal(1.90, 0.35), 1.0, 3.0))
        Lc = float(np.clip(np.exp(rng.normal(math.log(150.0), 0.35)), 50.0, 600.0))
        L50, s_det, L_w, beta = _draw_sel(False)
        bw = float(rng.uniform(0.15, 0.35))
        L = sample_filtered_fragments(
            n_items, alpha, Lc, L50, s_det, L_w, beta, rng,
            bimodal_weight=bw, bimodal_loc_cm=175.0, bimodal_sd_log=0.28,
        )
        tasks.append({"kind": "breakup", "L": L, "true_alpha": alpha, "true_Lc": Lc, "true_L50": L50, "true_beta": beta, "seed": idx})
        idx += 1

    # 4. Neutral-Source Nulls (exactly midway between H1 and H2)
    for _ in range(n_null_neutral):
        n_items = int(rng.integers(20, 36))
        alpha = 1.85
        Lc = 147.0
        L50, s_det, L_w, beta = _draw_sel(False)
        L = sample_filtered_fragments(n_items, alpha, Lc, L50, s_det, L_w, beta, rng)
        tasks.append({"kind": "null_neutral", "L": L, "true_alpha": alpha, "true_Lc": Lc, "true_L50": L50, "true_beta": beta, "seed": idx})
        idx += 1

    # 5. Extreme-Selection Confounding Nulls (same neutral source, wide unmodeled selection)
    for _ in range(n_null_confound):
        n_items = int(rng.integers(20, 36))
        alpha = 1.85
        Lc = 147.0
        L50, s_det, L_w, beta = _draw_sel(True)
        L = sample_filtered_fragments(n_items, alpha, Lc, L50, s_det, L_w, beta, rng)
        tasks.append({"kind": "null_confound", "L": L, "true_alpha": alpha, "true_Lc": Lc, "true_L50": L50, "true_beta": beta, "seed": idx})
        idx += 1

    return tasks


def run_control_swarm(
    n_workers: int = 2,
    n_draws_b: int = 1024,
    output_path: str = "results/control_swarm_summary.json",
) -> Dict:
    t0 = time.time()
    model_b = PrecomputedModelB(n_draws=n_draws_b, seed=123)
    model_c = ReferenceClassDiscriminant(shrinkage=0.15).fit_reference_classes(
        n_per_class=1000, n_range=(18, 35), seed=2026
    )
    tasks = generate_swarm_tasks()
    chunk_size = max(1, len(tasks) // (n_workers * 4))
    chunks = [tasks[i : i + chunk_size] for i in range(0, len(tasks), chunk_size)]

    rows: List[Dict[str, float]] = []
    if n_workers <= 1:
        for ch in chunks:
            rows.extend(_worker_eval_chunk((ch, model_b, model_c)))
    else:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            for part in ex.map(_worker_eval_chunk, [(ch, model_b, model_c) for ch in chunks]):
                rows.extend(part)

    # Split results by kind
    dive = [r for r in rows if r["kind"] == "dive"]
    ditch = [r for r in rows if r["kind"] == "ditching"]
    breakup = [r for r in rows if r["kind"] == "breakup"]
    null_neu = [r for r in rows if r["kind"] == "null_neutral"]
    null_con = [r for r in rows if r["kind"] == "null_confound"]

    bin_rows = dive + ditch
    y_bin = np.array([1] * len(dive) + [0] * len(ditch), dtype=int)

    score_a = np.array([r["A_alpha_tpl"] for r in bin_rows], dtype=float)
    score_b = np.array([r["B_log10_BF12"] for r in bin_rows], dtype=float)
    score_c = np.array([r["C_log_odds_12"] for r in bin_rows], dtype=float)

    auc_a = _roc_auc(y_bin, score_a)
    auc_b = _roc_auc(y_bin, score_b)
    auc_c = _roc_auc(y_bin, score_c)

    # 1,000 Label-scrambled permutation nulls on Model B scores
    rng_perm = np.random.default_rng(999)
    perm_aucs = [_roc_auc(rng_perm.permutation(y_bin), score_b) for _ in range(1000)]

    # Accuracy & strong-evidence metrics
    acc_b = float(np.mean((score_b > 0.0) == (y_bin == 1)))
    acc_c = float(np.mean((score_c > 0.0) == (y_bin == 1)))
    # Model A threshold = midpoint of dive/ditch median alpha_tpl
    thresh_a = 0.5 * (
        float(np.nanmedian([r["A_alpha_tpl"] for r in dive]))
        + float(np.nanmedian([r["A_alpha_tpl"] for r in ditch]))
    )
    acc_a = float(np.mean((score_a > thresh_a) == (y_bin == 1)))

    # 3-way classification accuracy on dive + ditch + breakup
    tri_rows = dive + ditch + breakup
    tri_true = np.array([0] * len(dive) + [1] * len(ditch) + [2] * len(breakup))
    tri_pred_b = np.array([int(np.argmax([r["B_P_H1"], r["B_P_H2"], r["B_P_H3"]])) for r in tri_rows])
    tri_pred_c = np.array([int(np.argmax([r["C_P_C1"], r["C_P_C2"], r["C_P_C3"]])) for r in tri_rows])

    # Neutral null FPRs (strong evidence |log10 BF_12| >= 1.0, substantial >= 0.5)
    neu_bf = np.array([r["B_log10_BF12"] for r in null_neu], dtype=float)
    con_bf = np.array([r["B_log10_BF12"] for r in null_con], dtype=float)
    neu_c = np.array([r["C_log_odds_12"] for r in null_neu], dtype=float)
    con_c = np.array([r["C_log_odds_12"] for r in null_con], dtype=float)

    # Power to reach strong evidence (|log10 BF_12| >= 1.0) in the right direction
    power_strong_dive = float(np.mean([r["B_log10_BF12"] >= 1.0 for r in dive]))
    power_strong_ditch = float(np.mean([r["B_log10_BF12"] <= -1.0 for r in ditch]))
    wrong_strong_dive = float(np.mean([r["B_log10_BF12"] <= -1.0 for r in dive]))
    wrong_strong_ditch = float(np.mean([r["B_log10_BF12"] >= 1.0 for r in ditch]))

    # Parameter recovery RMSE for latent alpha (Model A naive vs Model B selection-corrected)
    true_alpha_bin = np.array([r["true_alpha"] for r in bin_rows], dtype=float)
    a_hat_naive = np.array([r["A_alpha_tpl"] for r in bin_rows], dtype=float)
    b_hat_corr = np.array([r["B_alpha_bma"] for r in bin_rows], dtype=float)
    rmse_alpha_a = float(np.sqrt(np.nanmean((a_hat_naive - true_alpha_bin) ** 2)))
    bias_alpha_a = float(np.nanmean(a_hat_naive - true_alpha_bin))
    rmse_alpha_b = float(np.sqrt(np.nanmean((b_hat_corr - true_alpha_bin) ** 2)))
    bias_alpha_b = float(np.nanmean(b_hat_corr - true_alpha_bin))

    elapsed = time.time() - t0
    summary = {
        "elapsed_sec": round(elapsed, 2),
        "counts": {
            "planted_dive": len(dive),
            "planted_ditching": len(ditch),
            "planted_breakup": len(breakup),
            "total_planted": len(tri_rows),
            "null_neutral": len(null_neu),
            "null_extreme_selection": len(null_con),
            "null_label_permutations": len(perm_aucs),
            "total_controls": len(null_neu) + len(null_con) + len(perm_aucs),
        },
        "binary_dive_vs_ditching": {
            "Model_A_CSN": {"roc_auc": round(auc_a, 4), "accuracy": round(acc_a, 4), "alpha_thresh": round(thresh_a, 3)},
            "Model_B_Bayesian_Selection": {"roc_auc": round(auc_b, 4), "accuracy": round(acc_b, 4)},
            "Model_C_Reference_Class": {"roc_auc": round(auc_c, 4), "accuracy": round(acc_c, 4)},
        },
        "three_way_accuracy": {
            "Model_B": round(float(np.mean(tri_pred_b == tri_true)), 4),
            "Model_C": round(float(np.mean(tri_pred_c == tri_true)), 4),
        },
        "bayes_factor_power_and_error": {
            "power_strong_dive_BF_ge_1": round(power_strong_dive, 4),
            "power_strong_ditch_BF_le_m1": round(power_strong_ditch, 4),
            "wrong_strong_dive_BF_le_m1": round(wrong_strong_dive, 4),
            "wrong_strong_ditch_BF_ge_1": round(wrong_strong_ditch, 4),
            "median_log10_BF12_dive": round(float(np.median([r["B_log10_BF12"] for r in dive])), 4),
            "median_log10_BF12_ditching": round(float(np.median([r["B_log10_BF12"] for r in ditch])), 4),
            "median_log10_BF12_breakup": round(float(np.median([r["B_log10_BF12"] for r in breakup])), 4),
        },
        "alpha_recovery": {
            "Model_A_naive_rmse": round(rmse_alpha_a, 4),
            "Model_A_naive_bias": round(bias_alpha_a, 4),
            "Model_B_corrected_rmse": round(rmse_alpha_b, 4),
            "Model_B_corrected_bias": round(bias_alpha_b, 4),
        },
        "null_controls": {
            "neutral_null_FPR_strong_BF_ge_1": round(float(np.mean(np.abs(neu_bf) >= 1.0)), 4),
            "neutral_null_FPR_subst_BF_ge_05": round(float(np.mean(np.abs(neu_bf) >= 0.5)), 4),
            "neutral_null_mean_log10_BF12": round(float(np.mean(neu_bf)), 4),
            "neutral_null_sd_log10_BF12": round(float(np.std(neu_bf, ddof=1)), 4),
            "confound_null_FPR_strong_BF_ge_1": round(float(np.mean(np.abs(con_bf) >= 1.0)), 4),
            "confound_null_sd_log10_BF12": round(float(np.std(con_bf, ddof=1)), 4),
            "neutral_null_Model_C_abs_log_odds_ge_23": round(float(np.mean(np.abs(neu_c) >= math.log(10.0))), 4),
            "confound_null_Model_C_abs_log_odds_ge_23": round(float(np.mean(np.abs(con_c) >= math.log(10.0))), 4),
            "label_perm_auc_mean": round(float(np.mean(perm_aucs)), 4),
            "label_perm_auc_sd": round(float(np.std(perm_aucs, ddof=1)), 4),
        },
    }

    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    with open(output_path, "w") as f:
        json.dump(summary, f, indent=2)
    return summary


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--draws-b", type=int, default=1024)
    parser.add_argument("--out", type=str, default="results/control_swarm_summary.json")
    args = parser.parse_args()
    res = run_control_swarm(n_workers=args.workers, n_draws_b=args.draws_b, output_path=args.out)
    print(json.dumps(res, indent=2))
