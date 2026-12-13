# REFEREE_R1.md — Independent Blind CLEAN_ROOM Referee Audit (LEADS.md #49)

**Target Repository:** `mh370-fragment-powerlaw-2026` (development lane `mh370_fragment_powerlaw`)  
**Audited Commit:** `e3d06d509df91d0c217182f8f063237b69218821` (`HEAD -> main`)  
**Standard:** Clean-room blind refereeing protocol  
**Social Embargo:** Strictly private (GitHub + Zenodo only after acceptance; NO X/social).  
**Verdict:** **`VERDICT: ACCEPT`**

---

## 1. Executive Summary

This lane tests whether the recovered MH370 floating debris fragment-size catalog (27 official items from Table 2.6A of the July 2018 Malaysian ICAO Annex 13 *MH370 Safety Investigation Report*, Appendices 1.12A–1.12W) can statistically discriminate among high-energy steep ocean impact ($H_1$), controlled/low-angle water ditching ($H_2$), and in-flight breakup at altitude ($H_3$) once material-buoyancy filtering, perimeter waterlogging, ocean-drift biofouling survival, and beach-finder minimum-size censoring are explicitly modeled.

After an adversarial, end-to-end audit of git pre-registration ordering, primary-source MOT report transcriptions, mathematical proofs, numerical quadrature and Monte Carlo convergence, the 6,000-catalog control swarm, `pytest` regression tests, and a clean fresh-clone rerun, **all primary scientific claims and numbers hold without material error**:
- **Pre-registration integrity:** Strict pre-unblinding freeze verified (`1a69c38` before `dc34157`; zero post-freeze edits to `src/`, `data/`, `FREEZE.md`, or `ASSUMPTIONS.md`).
- **Primary-source catalog:** 27/27 items and statuses match MOT Table 2.6A verbatim; all 11 verbatim-text measurements match Appendix 1.12 texts to 0.1 cm; material audit (`26/27` composite honeycomb, `1/27` buoyant thermoplastic trim, `0/27` solid metal) is confirmed.
- **Exact non-identifiability theorem:** $(\alpha, \beta_{\text{drift}}) \mapsto (\alpha + \delta, \beta_{\text{drift}} + \delta)$ leaves Model B's log-likelihood invariant to `1.421e-14` (`< 1e-11`).
- **Reproducibility:** `8/8` pytest pass (`0.43s` in fresh clone); fresh-clone rerun reproduces all Model B, Model C, LOIO, MC-200, and 2D sensitivity surface numbers to `< 1e-13` (all rounded JSON values bit-identical; minor cross-host L-BFGS-B floating-point drift in losing Model A auxiliary fits noted below).
- **Headline conclusion:** **INCONCLUSIVE / NON-DECISIVE** ($\log_{10}\text{BF}_{12} = -0.746$ Tier 1, $-0.460$ Tier 2, $+0.121$ Tier 3, $+0.275$ Tier 1 $L_{\text{eq}}$, $-0.154$ verbatim-text-only; all far below the null-calibrated $|\log_{10}\text{BF}_{12}| \ge 2.0$ threshold).

---

## 2. Detailed Audit Checklist

### 2.1 Git Pre-Registration Ordering & Blinding Discipline — **PASS**
- `1a69c38` (`2026-12-13 13:07:54 -0500`): Committed `FREEZE.md`, `ASSUMPTIONS.md`, `data/mh370_debris_catalog.csv`, `results/control_swarm_summary.json`, `src/models.py`, `src/control_swarm.py`, `src/unblind_mh370.py`, and `tests/test_models.py` (7 pre-unblinding tests).
- `dc34157` (`2026-12-13 13:11:46 -0500`): Committed `results/unblinded_mh370_results.json`, `GRIEF.md`, `STATUS.md`, and 1 catalog-integrity regression test in `tests/test_models.py:152-163`.
- `e3d06d5` (`2026-12-13 13:13:01 -0500`): Updated `STATUS.md` with fresh-clone verification status.
- Verified `git diff 1a69c38..HEAD -- src/ data/ FREEZE.md ASSUMPTIONS.md` returns **0 bytes** (zero post-freeze modifications to models, priors, data, or pre-registration).

### 2.2 Test Suite (`pytest`) & Fresh-Clone Verification — **PASS**
- **In-repo pytest:** `python -m pytest -v` → **`8 passed in 0.82s`**.
- **Fresh-clone rerun** (isolated clean-room clone):
  - `pytest -v` → **`8 passed in 0.43s`**.
  - `python -m src.unblind_mh370` → reproduced all headline figures:
    - Tier 1 (`N=18`): `A_alpha_tpl=0.935`, `B_log10_BF12=-0.746` (`P_dive=0.085, P_ditch=0.472, P_breakup=0.444`), `C_log_odds12=-3.832`.
    - Tier 2 (`N=20`): `A_alpha_tpl=0.991`, `B_log10_BF12=-0.460` (`P_dive=0.131, P_ditch=0.377, P_breakup=0.492`), `C_log_odds12=-2.408`.
    - Tier 3 (`N=27`): `A_alpha_tpl=1.257`, `B_log10_BF12=+0.121` (`P_dive=0.252, P_ditch=0.191, P_breakup=0.557`), `C_log_odds12=-0.193`.
  - **Exact JSON diff audit:** Every Model B, Model C, LOIO, MC-200, and 2D sensitivity surface entry matches to `< 1e-13` (and all rounded fields are bit-identical). Across all 672 lines of `results/unblinded_mh370_results.json`, the only differences exceeding `1e-13` arise from cross-host SciPy `L-BFGS-B` finite-difference optimization in losing Model A's competing truncated lognormal/Weibull fits (max absolute diff `9.346e-04` on `Tier3_All_27_MOT_Items.Model_A_csn_auto_xmin.mu_lognormal: -0.9682 vs -0.9691`, where the likelihood surface is flat/boundary-constrained). Zero effect on any reported rounded statistic or conclusion.

### 2.3 Primary-Source MOT Table 2.6A Catalog Audit — **PASS**
- Verified `data/mh370_debris_catalog.csv:1-28` directly against `data/raw/MH370SafetyInvestigationReport.txt` (Page 392 / PDF page 438, Table 2.6A):
  - All 27 item IDs, part names, and official statuses match Table 2.6A verbatim.
  - Tier counts verified: Tier 1 (`Confirmed` 3 + `Almost certain` 7 + `Highly Likely` 8 = 18), Tier 2 (`+ Likely` 2 = 20), Tier 3 (`+ Not Identifiable` 7 = 27).
  - Material composition verified against `data/raw/appendices_txt/Appendix1.12*.txt`: **26/27 composite honeycomb sandwich panels** (including Item 22 GFRP skins with aluminum honeycomb core, Appendix 1.12R), **1/27 buoyant thermoplastic cabin trim** (Item 11, Appendix 1.12I), and **0/27 solid metallic fragments** (`src/unblind_mh370.py:201-210`, `tests/test_models.py:152-163`).
  - Spot-checked all 11 `verbatim_text` items (Items 1, 6, 7, 12, 13, 14, 18, 20, 21, 22, 23) against `data/raw/appendices_txt/`: every inch-to-cm conversion and mass matches to `0.1 cm` and `0.01 kg` (e.g., Item 6: 54 in = 137.2 cm, 8.44 kg; Item 7: 22 in = 55.9 cm, 0.31 kg; Item 12: 23×10 in = 58.4×25.4 cm; Item 18: 36×12 in = 91.4×30.5 cm, 3.34 kg; Item 20: 20×12 in = 50.8×30.5 cm, 0.315 kg; Item 22: 48 in = 121.9 cm, 4.77 kg).

### 2.4 Mathematical Proofs, Quadrature, & Monte Carlo Convergence — **PASS**
- **Exact $(\alpha, \beta_{\text{drift}})$ shift-invariance theorem (`ASSUMPTIONS.md:19-31`, `src/models.py:462-485`, `tests/test_models.py:62-89`):** Independently tested across $\delta \in \{-1.2, -0.5, 0.37, 0.73, 1.5\}$: maximum $|\Delta \ln \mathcal{L}| = 1.421 \times 10^{-14}$ (`< 1e-11`). The constant $-\beta_{\text{drift}}\ln 50$ cancels identically between `log_unnorm_obs` and `n_obs * log_Z`.
- **Small-$N$ Pareto MLE bias (`ASSUMPTIONS.md:35-44`, `src/models.py:91-95`, `tests/test_models.py:35-59`):** Exact inverse-Gamma proof ($\mathbb{E}[\hat{\alpha}_{\text{MLE}}] = \alpha + (\alpha - 1)/(n - 1)$) and unbiased MVUE $\hat{\alpha}_{\text{unb}} = 1 + (n-1)/S$ verified.
- **Model B quadrature check (`src/models.py:332-333, 470-472`):** Independently compared the frozen `G=256` `np.gradient` quadrature against a 16× finer `G=4096` exact trapezoidal rule (`np.trapezoid`) on identical prior draws:
  - Tier 1: `-0.74646` vs `-0.75444` (`|Δ| = 7.98e-03` dex)
  - Tier 2: `-0.45957` vs `-0.46766` (`|Δ| = 8.08e-03` dex)
  - Tier 3: `+0.12111` vs `+0.11418` (`|Δ| = 6.93e-03` dex)
  The `~0.008` dex offset is due to `np.gradient` assigning 2× the trapezoidal weight at the upper boundary `L = 350 cm` — negligible compared to the `±2.0` decision band.
- **Model B Monte Carlo convergence (`M=4,096` vs `M=32,768`):** Re-evaluated with 8× more draws across two independent seeds (`1001`, `2002`):
  - Tier 1: `-0.7754` / `-0.7929` (vs `-0.7465`)
  - Tier 2: `-0.4429` / `-0.4588` (vs `-0.4596`)
  - Tier 3: `+0.1264` / `+0.0927` (vs `+0.1211`)
  ESS values in `results/unblinded_mh370_results.json` are healthy (`138–1271`), confirming Monte Carlo stability to `~0.01–0.03` dex.

### 2.5 6,000-Catalog Control Swarm & Model Tournament — **PASS**
- Verified `src/control_swarm.py:92-306` and `results/control_swarm_summary.json:1-59`:
  - 3,000 planted catalogs (1,200 dive, 1,200 ditching, 600 breakup; $N \in [20, 35]$) + 3,000 null/confounding controls (1,000 neutral-source nulls, 1,000 extreme-selection confounding nulls, 1,000 label permutations).
  - Binary dive vs ditching ROC-AUC: Model A `0.9560`, Model B `0.9712`, Model C `0.9654` (all pass Gate 1 $\ge 0.90$).
  - Selection correction: Model A naive $\alpha$ bias = `-0.3564` (RMSE `0.5697`) vs Model B corrected bias = `+0.0187` (RMSE `0.3260`, `-42.8%` RMSE; passes Gate 2).
  - Label-permutation null AUC: `0.4998 ± 0.0121` (passes Gate 3, zero leakage).
  - Null calibration (Gate 4): Neutral-source null SD = `0.9744` (`30.0%` FPR at $|\log_{10}\text{BF}_{12}| \ge 1.0$); extreme-selection null SD = `1.2231` (`44.1%` FPR at $\ge 1.0$). Pre-registered decisive threshold $|\log_{10}\text{BF}_{12}| \ge 2.0$ + 3-model agreement + 0% LOIO flip + selection-grid sign stability is empirically justified.
  - Tournament outcome is properly documented (`GRIEF.md:25-29`, `STATUS.md:13-15`): Model B wins; Model A loses on `-0.356` censoring bias; Model C loses on $L_{\text{eq}}$ sign-flip (`-3.832 -> +2.064`) and Tier-3 LOIO instability (`22.2%` flip rate).

### 2.6 Unblinded MH370 Results & Sensitivity Checks — **PASS**
- All numbers in `STATUS.md:25-37` and `GRIEF.md:10-28` match `results/unblinded_mh370_results.json` exactly:
  - Tier 1 (`N=18`): $\log_{10}\text{BF}_{12} = -0.746$ (`P = 0.085 / 0.472 / 0.444`), LOIO range `[-0.916, -0.324]` (removing Item 1 Right Flaperon shifts to `-0.324`), ±15% photo-scaling MC 90% CI `[-1.093, -0.496]`.
  - Tier 2 (`N=20`): $\log_{10}\text{BF}_{12} = -0.460$ (`P = 0.131 / 0.377 / 0.492`), LOIO without Item 1 = `-0.004`.
  - Tier 3 (`N=27`): $\log_{10}\text{BF}_{12} = +0.121$ (`P = 0.252 / 0.191 / 0.557`).
  - Tier 1 $L_{\text{eq}}$ (`N=16`): $\log_{10}\text{BF}_{12} = +0.275$.
  - Verbatim-text-only (`N=11`): $\log_{10}\text{BF}_{12} = -0.154$.
  - 2D selection-bias surface (`results/unblinded_mh370_results.json:526-671`): sweeps continuously from `-5.0052` ($L_{50}=15, \beta_{\text{drift}}=0.0$) through `-1.1244` ($L_{50}=35, \beta_{\text{drift}}=0.50$) to `+0.4846` ($L_{50}=45, \beta_{\text{drift}}=0.75$), directly demonstrating selection-parameter confounding.

---

## 3. Non-Blocking Technical Notes (For Transparency Only)

None of the following four items affect any headline number, pass gate, or scientific conclusion, so they do **not** require a revision cycle:
1. **Model A upper-truncation asymmetry (`src/models.py:249-253`):** `fit_truncated_powerlaw` is both lower-truncated at `xmin` and upper-truncated at `xmax = 300 cm`, whereas competing `fit_truncated_lognormal`, `fit_truncated_weibull`, and `fit_shifted_exponential` are only lower-truncated at `xmin`. At `xmin = 20 cm`, `trunc_pl` still loses AICc despite this advantage; at `auto_xmin`, Vuong tests remain non-significant ($p \ge 0.14$).
2. **Model A auto-$x_{\min}$ bootstrap (`src/models.py:283-290`):** When `fixed_xmin is None`, the KS bootstrap holds `xmin` fixed at the KS-minimizing value rather than re-running `csn_select_xmin` per replicate (Clauset et al. 2009 §4.1), which biases `p_ks_bootstrap` upward (`0.81–0.95`). Non-blocking because Model A lost the tournament and no power-law claim is made.
3. **Model A Weibull lower bound on Tier 3 auto-$x_{\min}$ (`src/models.py:150`, `results/unblinded_mh370_results.json:324`):** `lambda_weibull_cm = 2.0` hits the lower optimization bound `math.log(2.0)` on the steep `xmin = 48.3 cm` tail, and cross-host `L-BFGS-B` finite-difference tolerances cause `~1e-4` drift in `mu_lognormal` on that flat tail.
4. **Model B quadrature endpoint weight (`src/models.py:333`):** `_GRID_DL = np.gradient(_GRID_L)` doubles the trapezoidal weight at the `L = 350 cm` endpoint, causing a `0.007–0.008` dex offset vs exact `G=4096` trapezoidal quadrature (negligible vs `±2.0` threshold).

---

## 4. Final Verdict

**`VERDICT: ACCEPT`**

The pre-registration, primary-source MOT catalog audit, mathematical proofs, 6,000-catalog control swarm, adversarial self-griefing (`GRIEF.md`), and clean-room fresh-clone reproduction all pass strict referee scrutiny. The conclusion — that recovered MH370 floating composite debris sizes ($N = 18\text{–}27$) are statistically inconclusive for discriminating high-energy dive vs controlled ditching once buoyancy, drift-survival, and beach-censoring biases are accounted for — is rigorously established and ready for archival (GitHub + Zenodo only; social embargo remains in effect).
