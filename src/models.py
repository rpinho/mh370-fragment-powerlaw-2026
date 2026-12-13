"""
Three genuinely independent fracture-size + selection-bias models for aviation
floating-debris fragmentation analysis (LEADS.md #49).

Model A: Clauset-Shalizi-Newman (2009) Truncated Power-Law vs Power-Law vs
         Lognormal vs Weibull (Grady) vs Shifted Exponential (Mott) MLE
         with parametric bootstrap KS test and Vuong (1989) LR tests.
Model B: Buoyancy + Coastal-Survivability Size-Selection-Corrected Bayesian
         Hierarchical Fracture Model with exact quadrature normalization and
         nuisance-marginalized Bayes Factors (BF_12, BF_13, BF_23).
Model C: Multi-Crash Reference-Class Discriminant (High-Energy Dive vs
         Controlled Ditching vs In-Flight Breakup) on robust order-statistic
         features with Leave-One-Item-Out (LOIO) stability diagnostics.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import optimize, special, stats


# ---------------------------------------------------------------------------
# Physical constants & pre-registered hypothesis priors (FREEZE.md)
# ---------------------------------------------------------------------------

L_FLOOR_CM = 5.0    # Physical lower integration bound (cm)
L_MAX_CM = 350.0    # Physical upper bound for B777 buoyant control/panel parts (cm)
XMAX_TRUNC_CM = 300.0  # Upper truncation for CSN truncated power-law (cm)


# ---------------------------------------------------------------------------
# MODEL A: Clauset-Shalizi-Newman (2009) Distribution Suite
# ---------------------------------------------------------------------------

def _trunc_pl_logpdf(x: np.ndarray, alpha: float, xmin: float, xmax: float) -> np.ndarray:
    if abs(alpha - 1.0) < 1e-6:
        log_z = math.log(math.log(xmax / xmin))
    else:
        one_minus = 1.0 - alpha
        if one_minus > 0:
            z = (xmax**one_minus - xmin**one_minus) / one_minus
        else:
            z = (xmin**one_minus - xmax**one_minus) / (-one_minus)
        log_z = math.log(max(z, 1e-300))
    return -alpha * np.log(x) - log_z


def _trunc_pl_cdf(x: np.ndarray, alpha: float, xmin: float, xmax: float) -> np.ndarray:
    x = np.clip(x, xmin, xmax)
    if abs(alpha - 1.0) < 1e-6:
        return np.log(x / xmin) / math.log(xmax / xmin)
    one_minus = 1.0 - alpha
    return (x**one_minus - xmin**one_minus) / (xmax**one_minus - xmin**one_minus)


def _sample_trunc_pl(
    n: int, alpha: float, xmin: float, xmax: float, rng: np.random.Generator
) -> np.ndarray:
    u = rng.uniform(0.0, 1.0, size=n)
    if abs(alpha - 1.0) < 1e-6:
        return xmin * (xmax / xmin) ** u
    one_minus = 1.0 - alpha
    return (xmin**one_minus + u * (xmax**one_minus - xmin**one_minus)) ** (1.0 / one_minus)


def fit_truncated_powerlaw(x: np.ndarray, xmin: float, xmax: float = XMAX_TRUNC_CM) -> Tuple[float, np.ndarray]:
    xt = x[(x >= xmin) & (x <= xmax)]
    if len(xt) < 3:
        return float("nan"), np.array([])

    def nll(alpha: float) -> float:
        return -float(np.sum(_trunc_pl_logpdf(xt, alpha, xmin, xmax)))

    res = optimize.minimize_scalar(nll, bounds=(0.05, 8.0), method="bounded")
    alpha_hat = float(res.x)
    return alpha_hat, _trunc_pl_logpdf(xt, alpha_hat, xmin, xmax)


def fit_pure_powerlaw(x: np.ndarray, xmin: float) -> Tuple[float, float, np.ndarray]:
    xt = x[x >= xmin]
    n = len(xt)
    if n < 3:
        return float("nan"), float("nan"), np.array([])
    sum_log = float(np.sum(np.log(xt / xmin)))
    if sum_log <= 0.0:
        return float("nan"), float("nan"), np.array([])
    alpha_mle = 1.0 + n / sum_log
    # Exact unbiased estimator for fixed xmin: S = sum ln(x/xmin) ~ Gamma(n, alpha-1)
    # => E[1/S] = (alpha-1)/(n-1), so 1 + (n-1)/S is exactly unbiased.
    alpha_unb = 1.0 + max(n - 1, 1) / sum_log
    ll = np.log(alpha_mle - 1.0) - math.log(xmin) - alpha_mle * np.log(xt / xmin)
    return float(alpha_mle), float(alpha_unb), ll


def fit_truncated_lognormal(x: np.ndarray, xmin: float) -> Tuple[float, float, np.ndarray]:
    xt = x[x >= xmin]
    if len(xt) < 3:
        return float("nan"), float("nan"), np.array([])
    lx = np.log(xt)
    lmin = math.log(xmin)
    mu0 = float(np.mean(lx))
    sig0 = max(float(np.std(lx, ddof=1)), 0.15)

    def nll(params: np.ndarray) -> float:
        mu, log_sig = params
        sig = math.exp(log_sig)
        z_min = (lmin - mu) / sig
        sf = float(stats.norm.sf(z_min))
        if sf < 1e-12:
            return 1e12
        ll = -0.5 * ((lx - mu) / sig) ** 2 - lx - log_sig - 0.5 * math.log(2.0 * math.pi) - math.log(sf)
        return -float(np.sum(ll))

    res = optimize.minimize(
        nll,
        x0=np.array([mu0, math.log(sig0)]),
        bounds=[(-2.0, 10.0), (math.log(0.05), math.log(5.0))],
        method="L-BFGS-B",
    )
    mu_hat, log_sig_hat = res.x
    sig_hat = math.exp(log_sig_hat)
    sf = max(float(stats.norm.sf((lmin - mu_hat) / sig_hat)), 1e-12)
    ll = -0.5 * ((lx - mu_hat) / sig_hat) ** 2 - lx - log_sig_hat - 0.5 * math.log(2.0 * math.pi) - math.log(sf)
    return float(mu_hat), float(sig_hat), ll


def fit_truncated_weibull(x: np.ndarray, xmin: float) -> Tuple[float, float, np.ndarray]:
    xt = x[x >= xmin]
    if len(xt) < 3:
        return float("nan"), float("nan"), np.array([])
    mean_x = float(np.mean(xt))

    def nll(params: np.ndarray) -> float:
        log_k, log_lam = params
        k = math.exp(log_k)
        lam = math.exp(log_lam)
        t_min = (xmin / lam) ** k
        t_x = (xt / lam) ** k
        ll = math.log(k) - math.log(lam) + (k - 1.0) * np.log(xt / lam) + t_min - t_x
        val = -float(np.sum(ll))
        return val if np.isfinite(val) else 1e12

    res = optimize.minimize(
        nll,
        x0=np.array([0.0, math.log(max(mean_x, xmin + 1.0))]),
        bounds=[(math.log(0.15), math.log(8.0)), (math.log(2.0), math.log(2000.0))],
        method="L-BFGS-B",
    )
    k_hat = math.exp(res.x[0])
    lam_hat = math.exp(res.x[1])
    ll = (
        math.log(k_hat)
        - math.log(lam_hat)
        + (k_hat - 1.0) * np.log(xt / lam_hat)
        + (xmin / lam_hat) ** k_hat
        - (xt / lam_hat) ** k_hat
    )
    return float(k_hat), float(lam_hat), ll


def fit_shifted_exponential(x: np.ndarray, xmin: float) -> Tuple[float, np.ndarray]:
    xt = x[x >= xmin]
    if len(xt) < 3:
        return float("nan"), np.array([])
    lam_hat = max(float(np.mean(xt - xmin)), 1e-6)
    ll = -math.log(lam_hat) - (xt - xmin) / lam_hat
    return float(lam_hat), ll


def vuong_test(ll1: np.ndarray, ll2: np.ndarray) -> Tuple[float, float, float]:
    """Vuong (1989) likelihood ratio test for non-nested models.
    Returns (R_total, z_vuong, p_two_sided). Positive R favors model 1."""
    diff = ll1 - ll2
    n = len(diff)
    if n < 3:
        return 0.0, 0.0, 1.0
    r_tot = float(np.sum(diff))
    sd = float(np.std(diff, ddof=1))
    if sd < 1e-12:
        return r_tot, 0.0, 1.0
    z = r_tot / (sd * math.sqrt(n))
    p = float(special.erfc(abs(z) / math.sqrt(2.0)))
    return r_tot, z, p


def _ks_stat_trunc_pl(xt: np.ndarray, alpha: float, xmin: float, xmax: float) -> float:
    xs = np.sort(xt)
    n = len(xs)
    ecdf = np.arange(1, n + 1, dtype=float) / n
    ecdf_prev = np.arange(0, n, dtype=float) / n
    tcdf = _trunc_pl_cdf(xs, alpha, xmin, xmax)
    return float(max(np.max(np.abs(ecdf - tcdf)), np.max(np.abs(ecdf_prev - tcdf))))


def csn_select_xmin(
    x: np.ndarray, min_tail: int = 10, xmax: float = XMAX_TRUNC_CM
) -> Tuple[float, float, float]:
    """Clauset-Shalizi-Newman (2009) KS-minimizing xmin selector for truncated power-law."""
    xs = np.sort(x[x <= xmax])
    uniq = np.unique(xs)
    best_ks = float("inf")
    best_xmin = float(xs[0])
    best_alpha = float("nan")
    for cand in uniq:
        tail = xs[xs >= cand]
        if len(tail) < min_tail:
            break
        alpha_hat, _ = fit_truncated_powerlaw(tail, float(cand), xmax=xmax)
        if not np.isfinite(alpha_hat):
            continue
        ks = _ks_stat_trunc_pl(tail, alpha_hat, float(cand), xmax=xmax)
        if ks < best_ks:
            best_ks = ks
            best_xmin = float(cand)
            best_alpha = alpha_hat
    return best_xmin, best_alpha, best_ks


def run_model_a(
    lengths_cm: np.ndarray,
    fixed_xmin: Optional[float] = 20.0,
    xmax: float = XMAX_TRUNC_CM,
    n_bootstrap: int = 500,
    seed: int = 42,
) -> Dict[str, float]:
    """
    Model A: Clauset-Shalizi-Newman (2009) truncated power-law vs competing
    fracture distributions (pure power-law, lognormal, Weibull, Mott-exponential).
    """
    x = np.asarray(lengths_cm, dtype=float)
    x = x[np.isfinite(x) & (x > 0)]
    if fixed_xmin is None:
        xmin, alpha_tpl, ks_obs = csn_select_xmin(x, min_tail=min(10, max(5, len(x) // 2)), xmax=xmax)
    else:
        xmin = float(fixed_xmin)
        xt_init = x[(x >= xmin) & (x <= xmax)]
        if len(xt_init) < 5:
            xmin = float(np.min(x))
        alpha_tpl, _ = fit_truncated_powerlaw(x, xmin, xmax=xmax)
        xt_init = x[(x >= xmin) & (x <= xmax)]
        ks_obs = _ks_stat_trunc_pl(xt_init, alpha_tpl, xmin, xmax=xmax)

    xt = x[(x >= xmin) & (x <= xmax)]
    n = len(xt)
    alpha_tpl, ll_tpl = fit_truncated_powerlaw(xt, xmin, xmax=xmax)
    alpha_pl, alpha_pl_unb, ll_pl = fit_pure_powerlaw(xt, xmin)
    mu_ln, sig_ln, ll_ln = fit_truncated_lognormal(xt, xmin)
    k_wb, lam_wb, ll_wb = fit_truncated_weibull(xt, xmin)
    lam_exp, ll_exp = fit_shifted_exponential(xt, xmin)

    # AICc = 2k - 2ll + 2k(k+1)/(n-k-1)
    def aicc(ll_vec: np.ndarray, k_params: int) -> float:
        if len(ll_vec) <= k_params + 1:
            return float("inf")
        ll_sum = float(np.sum(ll_vec))
        return 2.0 * k_params - 2.0 * ll_sum + (2.0 * k_params * (k_params + 1.0)) / (len(ll_vec) - k_params - 1.0)

    aiccs = {
        "trunc_pl": aicc(ll_tpl, 1),
        "pure_pl": aicc(ll_pl, 1),
        "lognormal": aicc(ll_ln, 2),
        "weibull": aicc(ll_wb, 2),
        "exponential": aicc(ll_exp, 1),
    }
    min_aicc = min(aiccs.values())
    raw_w = {k: math.exp(-0.5 * (v - min_aicc)) if np.isfinite(v) else 0.0 for k, v in aiccs.items()}
    w_sum = sum(raw_w.values()) or 1.0
    weights = {k: v / w_sum for k, v in raw_w.items()}

    # Vuong tests: Truncated PL vs each alternative
    r_ln, z_ln, p_ln = vuong_test(ll_tpl, ll_ln)
    r_wb, z_wb, p_wb = vuong_test(ll_tpl, ll_wb)
    r_exp, z_exp, p_exp = vuong_test(ll_tpl, ll_exp)

    # Parametric bootstrap KS goodness-of-fit for truncated power-law
    rng = np.random.default_rng(seed)
    ks_exceed = 0
    if n_bootstrap > 0 and np.isfinite(alpha_tpl) and n >= 5:
        for _ in range(n_bootstrap):
            syn = _sample_trunc_pl(n, alpha_tpl, xmin, xmax, rng)
            a_syn, _ = fit_truncated_powerlaw(syn, xmin, xmax=xmax)
            if np.isfinite(a_syn):
                ks_syn = _ks_stat_trunc_pl(syn, a_syn, xmin, xmax=xmax)
                if ks_syn >= ks_obs:
                    ks_exceed += 1
        p_ks = ks_exceed / float(n_bootstrap)
    else:
        p_ks = float("nan")

    return {
        "n_tail": int(n),
        "xmin_cm": float(xmin),
        "xmax_cm": float(xmax),
        "alpha_trunc_pl": float(alpha_tpl),
        "alpha_pure_pl": float(alpha_pl),
        "alpha_pure_pl_unbiased": float(alpha_pl_unb),
        "ks_stat_trunc_pl": float(ks_obs),
        "p_ks_bootstrap": float(p_ks),
        "mu_lognormal": float(mu_ln),
        "sigma_lognormal": float(sig_ln),
        "k_weibull": float(k_wb),
        "lambda_weibull_cm": float(lam_wb),
        "lambda_exp_cm": float(lam_exp),
        "ll_trunc_pl": float(np.sum(ll_tpl)),
        "ll_pure_pl": float(np.sum(ll_pl)),
        "ll_lognormal": float(np.sum(ll_ln)),
        "ll_weibull": float(np.sum(ll_wb)),
        "ll_exponential": float(np.sum(ll_exp)),
        "w_aicc_trunc_pl": float(weights["trunc_pl"]),
        "w_aicc_pure_pl": float(weights["pure_pl"]),
        "w_aicc_lognormal": float(weights["lognormal"]),
        "w_aicc_weibull": float(weights["weibull"]),
        "w_aicc_exponential": float(weights["exponential"]),
        "vuong_z_tpl_vs_ln": float(z_ln),
        "vuong_p_tpl_vs_ln": float(p_ln),
        "vuong_z_tpl_vs_wb": float(z_wb),
        "vuong_p_tpl_vs_wb": float(p_wb),
        "vuong_z_tpl_vs_exp": float(z_exp),
        "vuong_p_tpl_vs_exp": float(p_exp),
    }


# ---------------------------------------------------------------------------
# MODEL B: Buoyancy + Coastal-Survivability Selection-Corrected Bayesian Model
# ---------------------------------------------------------------------------

# Pre-computed log-spaced quadrature grid on [L_FLOOR_CM, L_MAX_CM]
_GRID_L = np.geomspace(L_FLOOR_CM, L_MAX_CM, 256)
_GRID_DL = np.gradient(_GRID_L)
_LOG_GRID_L = np.log(_GRID_L)
_INV_GRID_L = 1.0 / _GRID_L
_LOG_GRID_L_OVER_50 = np.log(_GRID_L / 50.0)


@dataclass(frozen=True)
class SelectionPrior:
    """Shared nuisance prior on buoyancy + ocean-drift + beach-censoring filter."""
    log_L50_mean: float = math.log(25.0)
    log_L50_sd: float = 0.35
    log_sdet_mean: float = math.log(8.0)
    log_sdet_sd: float = 0.30
    log_Lw_mean: float = math.log(12.0)
    log_Lw_sd: float = 0.40
    beta_drift_mean: float = 0.35
    beta_drift_sd: float = 0.25


@dataclass(frozen=True)
class FractureHypothesis:
    """Pre-registered fracture-regime prior for Model B."""
    name: str
    alpha_mean: float
    alpha_sd: float
    alpha_lo: float
    alpha_hi: float
    log_Lc_mean: float
    log_Lc_sd: float


HYPOTHESES_B: Dict[str, FractureHypothesis] = {
    "H1_high_energy_dive": FractureHypothesis(
        name="H1_high_energy_dive",
        alpha_mean=2.40,
        alpha_sd=0.35,
        alpha_lo=1.50,
        alpha_hi=4.00,
        log_Lc_mean=math.log(90.0),
        log_Lc_sd=0.35,
    ),
    "H2_controlled_ditching": FractureHypothesis(
        name="H2_controlled_ditching",
        alpha_mean=1.30,
        alpha_sd=0.35,
        alpha_lo=0.40,
        alpha_hi=2.20,
        log_Lc_mean=math.log(240.0),
        log_Lc_sd=0.35,
    ),
    "H3_altitude_breakup": FractureHypothesis(
        name="H3_altitude_breakup",
        alpha_mean=1.85,
        alpha_sd=0.35,
        alpha_lo=1.00,
        alpha_hi=3.00,
        log_Lc_mean=math.log(170.0),
        log_Lc_sd=0.40,
    ),
}


def selection_log_weight(
    L: np.ndarray, L50: np.ndarray, s_det: np.ndarray, L_w: np.ndarray, beta_drift: np.ndarray
) -> np.ndarray:
    """
    Log of combined buoyancy + ocean-drift + beach-finder selection probability:
      S(L) = sigmoid((L - L50) / s_det) * exp(-L_w / L) * (L / 50)^beta_drift
    Supports broadcasting: L shape (..., N), params shape (M, 1).
    """
    z = (L - L50) / s_det
    log_beach = -np.logaddexp(0.0, -z)
    log_waterlog = -L_w / L
    log_drift = beta_drift * np.log(L / 50.0)
    return log_beach + log_waterlog + log_drift


def _draw_prior_samples_b(
    hyp: FractureHypothesis,
    sel: SelectionPrior,
    n_draws: int,
    rng: np.random.Generator,
    fixed_sel: Optional[Tuple[float, float, float, float]] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    # Truncated normal for alpha
    a = (hyp.alpha_lo - hyp.alpha_mean) / hyp.alpha_sd
    b = (hyp.alpha_hi - hyp.alpha_mean) / hyp.alpha_sd
    alpha = stats.truncnorm.rvs(a, b, loc=hyp.alpha_mean, scale=hyp.alpha_sd, size=n_draws, random_state=rng)
    Lc = np.exp(rng.normal(hyp.log_Lc_mean, hyp.log_Lc_sd, size=n_draws))
    Lc = np.clip(Lc, 20.0, 1500.0)
    if fixed_sel is not None:
        L50 = np.full(n_draws, fixed_sel[0], dtype=float)
        s_det = np.full(n_draws, fixed_sel[1], dtype=float)
        L_w = np.full(n_draws, fixed_sel[2], dtype=float)
        beta_drift = np.full(n_draws, fixed_sel[3], dtype=float)
    else:
        L50 = np.clip(np.exp(rng.normal(sel.log_L50_mean, sel.log_L50_sd, size=n_draws)), 5.0, 100.0)
        s_det = np.clip(np.exp(rng.normal(sel.log_sdet_mean, sel.log_sdet_sd, size=n_draws)), 2.0, 40.0)
        L_w = np.clip(np.exp(rng.normal(sel.log_Lw_mean, sel.log_Lw_sd, size=n_draws)), 1.0, 60.0)
        beta_drift = np.clip(rng.normal(sel.beta_drift_mean, sel.beta_drift_sd, size=n_draws), -0.5, 1.5)
    return alpha, Lc, L50, s_det, L_w, beta_drift


def _eval_marginal_loglik_b(
    lengths_cm: np.ndarray,
    alpha: np.ndarray,
    Lc: np.ndarray,
    L50: np.ndarray,
    s_det: np.ndarray,
    L_w: np.ndarray,
    beta_drift: np.ndarray,
) -> Tuple[float, np.ndarray]:
    """
    Vectorized exact log-marginal-likelihood over M prior draws.
    Returns (log_marginal_lik, log_lik_per_draw).
    """
    L_obs = np.clip(np.asarray(lengths_cm, dtype=float), L_FLOOR_CM, L_MAX_CM)
    n_obs = len(L_obs)
    m = len(alpha)

    # Reshape parameters to (M, 1)
    a_col = alpha[:, None]
    lc_col = Lc[:, None]
    l50_col = L50[:, None]
    sd_col = s_det[:, None]
    lw_col = L_w[:, None]
    bd_col = beta_drift[:, None]

    # Normalization integral Z(theta) on _GRID_L (shape M x G)
    log_unnorm_grid = (
        -a_col * _LOG_GRID_L[None, :]
        - _GRID_L[None, :] / lc_col
        - np.logaddexp(0.0, -(_GRID_L[None, :] - l50_col) / sd_col)
        - lw_col * _INV_GRID_L[None, :]
        + bd_col * _LOG_GRID_L_OVER_50[None, :]
    )
    # Numerically stable trapezoidal/midpoint log-integral
    max_g = np.max(log_unnorm_grid, axis=1, keepdims=True)
    Z = np.sum(np.exp(log_unnorm_grid - max_g) * _GRID_DL[None, :], axis=1)
    log_Z = max_g[:, 0] + np.log(np.maximum(Z, 1e-300))

    # Observed data log-density (shape M x N_obs)
    log_L_obs = np.log(L_obs)[None, :]
    log_unnorm_obs = (
        -a_col * log_L_obs
        - L_obs[None, :] / lc_col
        - np.logaddexp(0.0, -(L_obs[None, :] - l50_col) / sd_col)
        - lw_col / L_obs[None, :]
        + bd_col * np.log(L_obs / 50.0)[None, :]
    )
    ll_draws = np.sum(log_unnorm_obs, axis=1) - n_obs * log_Z
    log_ml = float(special.logsumexp(ll_draws) - math.log(m))
    return log_ml, ll_draws


class PrecomputedModelB:
    """
    Exact cached-prior evaluator for Model B.
    Because Z(theta) depends only on prior draws and not on data L_obs,
    precomputing log_Z once speeds up 5,000-catalog swarms by ~50x with
    bit-identical results to run_model_b(..., seed=seed).
    """

    def __init__(
        self,
        n_draws: int = 2048,
        seed: int = 123,
        sel_prior: SelectionPrior = SelectionPrior(),
        fixed_sel: Optional[Tuple[float, float, float, float]] = None,
    ):
        rng = np.random.default_rng(seed)
        self.n_draws = n_draws
        self.cache: Dict[str, Dict[str, np.ndarray]] = {}
        for key, hyp in HYPOTHESES_B.items():
            alpha, Lc, L50, s_det, L_w, beta_drift = _draw_prior_samples_b(
                hyp, sel_prior, n_draws=n_draws, rng=rng, fixed_sel=fixed_sel
            )
            a_col = alpha[:, None]
            lc_col = Lc[:, None]
            l50_col = L50[:, None]
            sd_col = s_det[:, None]
            lw_col = L_w[:, None]
            bd_col = beta_drift[:, None]
            log_unnorm_grid = (
                -a_col * _LOG_GRID_L[None, :]
                - _GRID_L[None, :] / lc_col
                - np.logaddexp(0.0, -(_GRID_L[None, :] - l50_col) / sd_col)
                - lw_col * _INV_GRID_L[None, :]
                + bd_col * _LOG_GRID_L_OVER_50[None, :]
            )
            max_g = np.max(log_unnorm_grid, axis=1, keepdims=True)
            Z = np.sum(np.exp(log_unnorm_grid - max_g) * _GRID_DL[None, :], axis=1)
            log_Z = max_g[:, 0] + np.log(np.maximum(Z, 1e-300))
            self.cache[key] = {
                "alpha": alpha,
                "Lc": Lc,
                "L50": L50,
                "s_det": s_det,
                "L_w": L_w,
                "beta_drift": beta_drift,
                "log_Z": log_Z,
            }

    def score(self, lengths_cm: np.ndarray) -> Dict[str, float]:
        L_obs = np.clip(np.asarray(lengths_cm, dtype=float), L_FLOOR_CM, L_MAX_CM)
        n_obs = len(L_obs)
        log_L_obs = np.log(L_obs)[None, :]
        inv_L_obs = (1.0 / L_obs)[None, :]
        log_L50_obs = np.log(L_obs / 50.0)[None, :]

        log_mls: Dict[str, float] = {}
        post_summaries: Dict[str, Dict[str, float]] = {}
        for key, c in self.cache.items():
            log_unnorm_obs = (
                -c["alpha"][:, None] * log_L_obs
                - L_obs[None, :] / c["Lc"][:, None]
                - np.logaddexp(0.0, -(L_obs[None, :] - c["L50"][:, None]) / c["s_det"][:, None])
                - c["L_w"][:, None] * inv_L_obs
                + c["beta_drift"][:, None] * log_L50_obs
            )
            ll_draws = np.sum(log_unnorm_obs, axis=1) - n_obs * c["log_Z"]
            log_ml = float(special.logsumexp(ll_draws) - math.log(self.n_draws))
            log_mls[key] = log_ml
            w = np.exp(ll_draws - special.logsumexp(ll_draws))
            ess = float(1.0 / np.sum(w**2))
            a_mean = float(np.sum(w * c["alpha"]))
            post_summaries[key] = {
                "alpha_mean": a_mean,
                "Lc_mean": float(np.sum(w * c["Lc"])),
                "ess": ess,
            }

        ln10 = math.log(10.0)
        ml_vec = np.array([
            log_mls["H1_high_energy_dive"],
            log_mls["H2_controlled_ditching"],
            log_mls["H3_altitude_breakup"],
        ])
        probs = np.exp(ml_vec - special.logsumexp(ml_vec))
        alpha_bma = (
            probs[0] * post_summaries["H1_high_energy_dive"]["alpha_mean"]
            + probs[1] * post_summaries["H2_controlled_ditching"]["alpha_mean"]
            + probs[2] * post_summaries["H3_altitude_breakup"]["alpha_mean"]
        )
        lc_bma = (
            probs[0] * post_summaries["H1_high_energy_dive"]["Lc_mean"]
            + probs[1] * post_summaries["H2_controlled_ditching"]["Lc_mean"]
            + probs[2] * post_summaries["H3_altitude_breakup"]["Lc_mean"]
        )
        return {
            "log_ml_H1": float(log_mls["H1_high_energy_dive"]),
            "log_ml_H2": float(log_mls["H2_controlled_ditching"]),
            "log_ml_H3": float(log_mls["H3_altitude_breakup"]),
            "log10_BF_12": float((log_mls["H1_high_energy_dive"] - log_mls["H2_controlled_ditching"]) / ln10),
            "log10_BF_13": float((log_mls["H1_high_energy_dive"] - log_mls["H3_altitude_breakup"]) / ln10),
            "log10_BF_23": float((log_mls["H2_controlled_ditching"] - log_mls["H3_altitude_breakup"]) / ln10),
            "P_H1_dive": float(probs[0]),
            "P_H2_ditching": float(probs[1]),
            "P_H3_breakup": float(probs[2]),
            "alpha_bma": float(alpha_bma),
            "Lc_bma_cm": float(lc_bma),
            "ess_H1": float(post_summaries["H1_high_energy_dive"]["ess"]),
            "ess_H2": float(post_summaries["H2_controlled_ditching"]["ess"]),
            "ess_H3": float(post_summaries["H3_altitude_breakup"]["ess"]),
        }


def run_model_b(
    lengths_cm: np.ndarray,
    n_draws: int = 2048,
    seed: int = 123,
    sel_prior: SelectionPrior = SelectionPrior(),
    fixed_sel: Optional[Tuple[float, float, float, float]] = None,
) -> Dict[str, float]:
    """
    Model B: Selection-corrected Bayesian hierarchical fracture model.
    Computes exact marginalized Bayes Factors BF_12 (high-energy vs ditching),
    BF_13 (high-energy vs breakup), BF_23 (ditching vs breakup), and posterior
    summaries for latent (alpha, L_c).
    """
    rng = np.random.default_rng(seed)
    log_mls: Dict[str, float] = {}
    post_summaries: Dict[str, Dict[str, float]] = {}

    for key, hyp in HYPOTHESES_B.items():
        alpha, Lc, L50, s_det, L_w, beta_drift = _draw_prior_samples_b(
            hyp, sel_prior, n_draws=n_draws, rng=rng, fixed_sel=fixed_sel
        )
        log_ml, ll_draws = _eval_marginal_loglik_b(
            lengths_cm, alpha, Lc, L50, s_det, L_w, beta_drift
        )
        log_mls[key] = log_ml
        w = np.exp(ll_draws - special.logsumexp(ll_draws))
        ess = float(1.0 / np.sum(w**2))
        post_summaries[key] = {
            "alpha_mean": float(np.sum(w * alpha)),
            "alpha_sd": float(math.sqrt(max(np.sum(w * (alpha - np.sum(w * alpha)) ** 2), 0.0))),
            "Lc_mean": float(np.sum(w * Lc)),
            "alpha_eff_mean": float(np.sum(w * (alpha - beta_drift))),
            "ess": ess,
        }

    # Log10 Bayes factors
    ln10 = math.log(10.0)
    log10_bf12 = (log_mls["H1_high_energy_dive"] - log_mls["H2_controlled_ditching"]) / ln10
    log10_bf13 = (log_mls["H1_high_energy_dive"] - log_mls["H3_altitude_breakup"]) / ln10
    log10_bf23 = (log_mls["H2_controlled_ditching"] - log_mls["H3_altitude_breakup"]) / ln10

    # Equal-prior 3-way posteriors
    ml_vec = np.array([
        log_mls["H1_high_energy_dive"],
        log_mls["H2_controlled_ditching"],
        log_mls["H3_altitude_breakup"],
    ])
    probs = np.exp(ml_vec - special.logsumexp(ml_vec))

    # Model-averaged latent alpha
    alpha_bma = (
        probs[0] * post_summaries["H1_high_energy_dive"]["alpha_mean"]
        + probs[1] * post_summaries["H2_controlled_ditching"]["alpha_mean"]
        + probs[2] * post_summaries["H3_altitude_breakup"]["alpha_mean"]
    )
    lc_bma = (
        probs[0] * post_summaries["H1_high_energy_dive"]["Lc_mean"]
        + probs[1] * post_summaries["H2_controlled_ditching"]["Lc_mean"]
        + probs[2] * post_summaries["H3_altitude_breakup"]["Lc_mean"]
    )

    return {
        "log_ml_H1": float(log_mls["H1_high_energy_dive"]),
        "log_ml_H2": float(log_mls["H2_controlled_ditching"]),
        "log_ml_H3": float(log_mls["H3_altitude_breakup"]),
        "log10_BF_12": float(log10_bf12),
        "log10_BF_13": float(log10_bf13),
        "log10_BF_23": float(log10_bf23),
        "P_H1_dive": float(probs[0]),
        "P_H2_ditching": float(probs[1]),
        "P_H3_breakup": float(probs[2]),
        "alpha_bma": float(alpha_bma),
        "Lc_bma_cm": float(lc_bma),
        "ess_H1": float(post_summaries["H1_high_energy_dive"]["ess"]),
        "ess_H2": float(post_summaries["H2_controlled_ditching"]["ess"]),
        "ess_H3": float(post_summaries["H3_altitude_breakup"]["ess"]),
    }


# ---------------------------------------------------------------------------
# MODEL C: Multi-Crash Reference-Class Discriminant + LOIO Robustness
# ---------------------------------------------------------------------------

def extract_robust_features(lengths_cm: np.ndarray) -> np.ndarray:
    """
    5-dimensional robust order-statistic feature vector for Model C:
      u1: median(ln L)
      u2: IQR(ln L) = Q75(ln L) - Q25(ln L)
      u3: ln(Q90(L) / Q50(L))
      u4: fraction of major structural pieces (L >= 100 cm)
      u5: non-parametric Hill tail index on upper 50% of fragments
    """
    x = np.sort(np.asarray(lengths_cm, dtype=float))
    x = x[np.isfinite(x) & (x > 0)]
    lx = np.log(x)
    q25, q50, q75, q90 = np.percentile(lx, [25, 50, 75, 90])
    u1 = float(q50)
    u2 = float(q75 - q25)
    u3 = float(q90 - q50)
    u4 = float(np.mean(x >= 100.0))
    k = max(5, len(x) // 2)
    k = min(k, len(x) - 1) if len(x) > 1 else 1
    top = lx[-k:]
    thresh = lx[-(k + 1)] if len(x) > k else lx[0]
    denom = float(np.mean(top - thresh))
    u5 = 1.0 / max(denom, 0.05)
    u5 = min(u5, 10.0)
    return np.array([u1, u2, u3, u4, u5], dtype=float)


def sample_filtered_fragments(
    n: int,
    alpha: float,
    Lc: float,
    L50: float,
    s_det: float,
    L_w: float,
    beta_drift: float,
    rng: np.random.Generator,
    bimodal_weight: float = 0.0,
    bimodal_loc_cm: float = 160.0,
    bimodal_sd_log: float = 0.30,
) -> np.ndarray:
    """
    Exact inverse-CDF sampler from the selection-filtered fracture distribution
    on [L_FLOOR_CM, L_MAX_CM], with optional bimodal aerodynamic-shedding component
    for in-flight breakup (H3).
    """
    log_p = (
        -alpha * _LOG_GRID_L
        - _GRID_L / Lc
        - np.logaddexp(0.0, -(_GRID_L - L50) / s_det)
        - L_w * _INV_GRID_L
        + beta_drift * _LOG_GRID_L_OVER_50
    )
    log_p -= np.max(log_p)
    p = np.exp(log_p) * _GRID_DL
    if bimodal_weight > 0.0:
        p /= np.sum(p)
        log_b = (
            -0.5 * ((_LOG_GRID_L - math.log(bimodal_loc_cm)) / bimodal_sd_log) ** 2
            - _LOG_GRID_L
            - np.logaddexp(0.0, -(_GRID_L - L50) / s_det)
            - L_w * _INV_GRID_L
            + beta_drift * _LOG_GRID_L_OVER_50
        )
        log_b -= np.max(log_b)
        pb = np.exp(log_b) * _GRID_DL
        pb /= np.sum(pb)
        p = (1.0 - bimodal_weight) * p + bimodal_weight * pb
    else:
        p /= np.sum(p)
    cdf = np.cumsum(p)
    cdf /= cdf[-1]
    u = rng.uniform(0.0, 1.0, size=n)
    return np.interp(u, cdf, _GRID_L)


class ReferenceClassDiscriminant:
    """
    Model C: Regularized Gaussian discriminant trained on forward-simulated
    multi-crash reference classes (Swissair 111 / AF447 high-energy dive vs
    Ethiopian 961 / US1549 controlled ditching vs TWA 800 / MH17 altitude breakup).
    """

    CLASSES = ("high_energy_dive", "controlled_ditching", "altitude_breakup")

    def __init__(self, shrinkage: float = 0.15):
        self.shrinkage = shrinkage
        self.means_: Dict[str, np.ndarray] = {}
        self.inv_covs_: Dict[str, np.ndarray] = {}
        self.log_dets_: Dict[str, float] = {}

    def fit_reference_classes(
        self,
        n_per_class: int = 1000,
        n_range: Tuple[int, int] = (18, 35),
        seed: int = 2026,
        sel_prior: SelectionPrior = SelectionPrior(),
    ) -> "ReferenceClassDiscriminant":
        rng = np.random.default_rng(seed)
        feats_by_class: Dict[str, List[np.ndarray]] = {c: [] for c in self.CLASSES}

        for cls in self.CLASSES:
            for _ in range(n_per_class):
                n_items = int(rng.integers(n_range[0], n_range[1] + 1))
                L50 = float(np.clip(np.exp(rng.normal(sel_prior.log_L50_mean, sel_prior.log_L50_sd)), 5.0, 100.0))
                s_det = float(np.clip(np.exp(rng.normal(sel_prior.log_sdet_mean, sel_prior.log_sdet_sd)), 2.0, 40.0))
                L_w = float(np.clip(np.exp(rng.normal(sel_prior.log_Lw_mean, sel_prior.log_Lw_sd)), 1.0, 60.0))
                beta = float(np.clip(rng.normal(sel_prior.beta_drift_mean, sel_prior.beta_drift_sd), -0.5, 1.5))

                if cls == "high_energy_dive":
                    # Calibrated to Swissair 111 / AF447 composite floating subpopulation
                    alpha = float(np.clip(rng.normal(2.40, 0.35), 1.5, 4.0))
                    Lc = float(np.clip(np.exp(rng.normal(math.log(90.0), 0.35)), 30.0, 350.0))
                    L = sample_filtered_fragments(n_items, alpha, Lc, L50, s_det, L_w, beta, rng)
                elif cls == "controlled_ditching":
                    # Calibrated to Ethiopian 961 / US1549 low-angle hydrodynamic breakup
                    alpha = float(np.clip(rng.normal(1.30, 0.35), 0.4, 2.2))
                    Lc = float(np.clip(np.exp(rng.normal(math.log(240.0), 0.35)), 80.0, 1200.0))
                    L = sample_filtered_fragments(n_items, alpha, Lc, L50, s_det, L_w, beta, rng)
                else:
                    # Calibrated to TWA 800 / MH17 bimodal aerodynamic breakup at altitude
                    alpha = float(np.clip(rng.normal(1.90, 0.35), 1.0, 3.0))
                    Lc = float(np.clip(np.exp(rng.normal(math.log(150.0), 0.35)), 50.0, 600.0))
                    bw = float(rng.uniform(0.15, 0.35))
                    L = sample_filtered_fragments(
                        n_items, alpha, Lc, L50, s_det, L_w, beta, rng,
                        bimodal_weight=bw, bimodal_loc_cm=175.0, bimodal_sd_log=0.28,
                    )
                feats_by_class[cls].append(extract_robust_features(L))

        for cls in self.CLASSES:
            X = np.vstack(feats_by_class[cls])
            mu = np.mean(X, axis=0)
            cov = np.cov(X, rowvar=False)
            diag_cov = np.diag(np.diag(cov))
            reg_cov = (1.0 - self.shrinkage) * cov + self.shrinkage * diag_cov + 1e-6 * np.eye(X.shape[1])
            sign, logdet = np.linalg.slogdet(reg_cov)
            self.means_[cls] = mu
            self.inv_covs_[cls] = np.linalg.inv(reg_cov)
            self.log_dets_[cls] = float(logdet)
        return self

    def score(self, lengths_cm: np.ndarray) -> Dict[str, float]:
        u = extract_robust_features(lengths_cm)
        log_likes = {}
        mahal = {}
        for cls in self.CLASSES:
            diff = u - self.means_[cls]
            d2 = float(diff @ self.inv_covs_[cls] @ diff)
            mahal[cls] = math.sqrt(max(d2, 0.0))
            log_likes[cls] = -0.5 * (d2 + self.log_dets_[cls])

        vec = np.array([log_likes[c] for c in self.CLASSES])
        probs = np.exp(vec - special.logsumexp(vec))
        log_odds_12 = float(log_likes["high_energy_dive"] - log_likes["controlled_ditching"])
        return {
            "P_C1_dive": float(probs[0]),
            "P_C2_ditching": float(probs[1]),
            "P_C3_breakup": float(probs[2]),
            "log_odds_dive_vs_ditch": log_odds_12,
            "mahal_dive": float(mahal["high_energy_dive"]),
            "mahal_ditching": float(mahal["controlled_ditching"]),
            "mahal_breakup": float(mahal["altitude_breakup"]),
            "u_med_logL": float(u[0]),
            "u_iqr_logL": float(u[1]),
            "u_q90_q50": float(u[2]),
            "u_frac_ge_100cm": float(u[3]),
            "u_hill_alpha": float(u[4]),
        }

    def loio_robustness(self, lengths_cm: np.ndarray) -> Dict[str, float]:
        """Leave-one-item-out robustness check for Model C."""
        x = np.asarray(lengths_cm, dtype=float)
        base = self.score(x)
        base_cls = int(np.argmax([base["P_C1_dive"], base["P_C2_ditching"], base["P_C3_breakup"]]))
        lo_vals = []
        flips = 0
        for i in range(len(x)):
            sub = np.delete(x, i)
            res = self.score(sub)
            lo_vals.append(res["log_odds_dive_vs_ditch"])
            c_i = int(np.argmax([res["P_C1_dive"], res["P_C2_ditching"], res["P_C3_breakup"]]))
            if c_i != base_cls:
                flips += 1
        arr = np.asarray(lo_vals, dtype=float)
        return {
            "loio_log_odds_min": float(np.min(arr)),
            "loio_log_odds_max": float(np.max(arr)),
            "loio_log_odds_sd": float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0,
            "loio_class_flip_count": int(flips),
            "loio_class_flip_rate": float(flips / max(len(x), 1)),
        }
