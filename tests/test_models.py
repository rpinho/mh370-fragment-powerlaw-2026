"""
Permanent pytest regression & mathematical-invariant tests for LEADS.md #49.
"""

from __future__ import annotations

import math
import numpy as np
import pytest

from src.models import (
    L_FLOOR_CM,
    L_MAX_CM,
    PrecomputedModelB,
    ReferenceClassDiscriminant,
    _eval_marginal_loglik_b,
    _sample_trunc_pl,
    fit_pure_powerlaw,
    fit_truncated_powerlaw,
    run_model_a,
    run_model_b,
    sample_filtered_fragments,
    vuong_test,
)


def test_truncated_powerlaw_mle_recovers_alpha():
    rng = np.random.default_rng(42)
    true_alpha = 2.35
    x = _sample_trunc_pl(4000, true_alpha, xmin=20.0, xmax=300.0, rng=rng)
    alpha_hat, _ = fit_truncated_powerlaw(x, xmin=20.0, xmax=300.0)
    assert abs(alpha_hat - true_alpha) < 0.06


def test_small_n_pure_powerlaw_mle_positive_bias_and_unbiased_correction():
    """
    Regression test & proof verification for ASSUMPTIONS.md:
    For fixed xmin, S = sum ln(x/xmin) ~ Gamma(n, alpha-1), so E[1/S] = (alpha-1)/(n-1).
    Thus MLE = 1 + n/S has exact positive bias +(alpha-1)/(n-1), while
    alpha_unb = 1 + (n-1)/S is exactly unbiased.
    (Regression: previously used (n-2)/S which is only for estimated xmin = x_(1)
    and gave -0.078 negative bias when xmin is fixed.)
    """
    rng = np.random.default_rng(7)
    true_alpha = 2.5
    n = 25
    xmin = 20.0
    mles, unbs = [], []
    for _ in range(1500):
        u = rng.uniform(0.0, 1.0, size=n)
        x = xmin * (1.0 - u) ** (-1.0 / (true_alpha - 1.0))
        a_mle, a_unb, _ = fit_pure_powerlaw(x, xmin=xmin)
        mles.append(a_mle)
        unbs.append(a_unb)
    mean_mle = float(np.mean(mles))
    mean_unb = float(np.mean(unbs))
    expected_bias = (true_alpha - 1.0) * (n / (n - 1.0) - 1.0)
    assert mean_mle - true_alpha > 0.04  # Strictly positively biased at N=25
    assert abs(mean_unb - true_alpha) < 0.03  # Unbiased estimator recovers true_alpha


def test_exact_alpha_beta_identifiability_degeneracy_in_model_b():
    """
    Mathematical proof test for ASSUMPTIONS.md:
    In p_obs(L) ~ L^{-(alpha - beta_drift)} * exp(-L/Lc - Lw/L) * sigmoid((L-L50)/s),
    shifting (alpha, beta_drift) -> (alpha + delta, beta_drift + delta) leaves
    the likelihood IDENTICALLY invariant to machine precision.
    """
    L = np.array([25.0, 38.0, 52.0, 74.0, 110.0, 185.0, 230.0])
    delta = 0.73
    ll1, _ = _eval_marginal_loglik_b(
        L,
        alpha=np.array([2.2]),
        Lc=np.array([120.0]),
        L50=np.array([25.0]),
        s_det=np.array([8.0]),
        L_w=np.array([12.0]),
        beta_drift=np.array([0.35]),
    )
    ll2, _ = _eval_marginal_loglik_b(
        L,
        alpha=np.array([2.2 + delta]),
        Lc=np.array([120.0]),
        L50=np.array([25.0]),
        s_det=np.array([8.0]),
        L_w=np.array([12.0]),
        beta_drift=np.array([0.35 + delta]),
    )
    assert abs(ll1 - ll2) < 1e-11


def test_beach_censoring_biases_naive_csn_downward():
    """
    Counterexample test for ASSUMPTIONS.md:
    When true source is steep high-energy (alpha=2.5) but beach-finder censoring
    has L50=45 cm, naive CSN fit from xmin=20 cm severely underestimates alpha.
    """
    rng = np.random.default_rng(101)
    L = sample_filtered_fragments(
        n=2000, alpha=2.5, Lc=500.0, L50=45.0, s_det=8.0, L_w=10.0, beta_drift=0.0, rng=rng
    )
    res_a = run_model_a(L, fixed_xmin=20.0, n_bootstrap=0, seed=1)
    # Naive alpha_trunc_pl is pulled dramatically below true 2.5
    assert res_a["alpha_trunc_pl"] < 2.0


def test_vuong_test_antisymmetry():
    ll1 = np.array([-2.0, -1.5, -3.1, -2.4, -1.8, -2.9])
    ll2 = np.array([-2.3, -1.2, -3.5, -2.1, -2.2, -3.0])
    r12, z12, p12 = vuong_test(ll1, ll2)
    r21, z21, p21 = vuong_test(ll2, ll1)
    assert abs(r12 + r21) < 1e-12
    assert abs(z12 + z21) < 1e-12
    assert abs(p12 - p21) < 1e-12


def test_model_b_and_c_separate_clean_planted_regimes():
    rng = np.random.default_rng(2026)
    L_dive = sample_filtered_fragments(30, alpha=2.6, Lc=80.0, L50=25.0, s_det=8.0, L_w=12.0, beta_drift=0.35, rng=rng)
    L_ditch = sample_filtered_fragments(30, alpha=1.1, Lc=260.0, L50=25.0, s_det=8.0, L_w=12.0, beta_drift=0.35, rng=rng)

    b_dive = run_model_b(L_dive, n_draws=512, seed=11)
    b_ditch = run_model_b(L_ditch, n_draws=512, seed=11)
    assert b_dive["log10_BF_12"] > b_ditch["log10_BF_12"]

    mc = ReferenceClassDiscriminant(shrinkage=0.15).fit_reference_classes(n_per_class=200, seed=7)
    c_dive = mc.score(L_dive)
    c_ditch = mc.score(L_ditch)
    assert c_dive["log_odds_dive_vs_ditch"] > c_ditch["log_odds_dive_vs_ditch"]

    loio = mc.loio_robustness(L_dive)
    assert 0.0 <= loio["loio_class_flip_rate"] <= 1.0
    assert loio["loio_log_odds_min"] <= loio["loio_log_odds_max"]


def test_determinism_all_three_models():
    L = np.array([24.0, 28.0, 35.0, 42.0, 50.0, 55.0, 62.0, 70.0, 88.0, 120.0, 210.0, 232.0])
    a1 = run_model_a(L, fixed_xmin=20.0, n_bootstrap=50, seed=5)
    a2 = run_model_a(L, fixed_xmin=20.0, n_bootstrap=50, seed=5)
    assert a1 == a2

    b1 = run_model_b(L, n_draws=256, seed=9)
    b2 = run_model_b(L, n_draws=256, seed=9)
    assert b1 == b2

    pb = PrecomputedModelB(n_draws=256, seed=9)
    b3 = pb.score(L)
    for k in ("log_ml_H1", "log_ml_H2", "log_ml_H3", "log10_BF_12", "alpha_bma"):
        assert abs(b1[k] - b3[k]) < 1e-11


def test_official_catalog_integrity_and_zero_solid_metal():
    from src.unblind_mh370 import load_catalog

    rows = load_catalog("data/mh370_debris_catalog.csv")
    assert len(rows) == 27
    tier1 = [r for r in rows if r["tier"] <= 1]
    tier2 = [r for r in rows if r["tier"] <= 2]
    assert len(tier1) == 18
    assert len(tier2) == 20
    assert all(r["length_max_cm"] >= 20.0 for r in rows)
    assert sum(1 for r in rows if "honeycomb" in r["material"].lower()) == 26
    assert sum(1 for r in rows if r["material"].lower() in ("aluminum", "steel", "titanium", "metal")) == 0

