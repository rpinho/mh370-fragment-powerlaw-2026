# LAUNCH_FACTS.md — MH370 Fragment-Size Power-Law & Selection-Bias Study (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

## Publication & Provenance
- **Repository:** https://github.com/rpinho/mh370-fragment-powerlaw-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25164839 (Concept DOI: `10.5281/zenodo.25164838`; Record: https://zenodo.org/records/25164839)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1) performed by AI agents; numbers reproduced from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R1 `VERDICT: ACCEPT` (`8/8` pytest passed, primary-source MOT Table 2.6A & Appendix 1.12 audit, exact shift-invariance proof verified to `1.421e-14 < 1e-11`, quadrature & Monte Carlo convergence verified, fresh-clone reproducibility verified — see `REFEREE_R1.md`).
- **License:** CC-BY-4.0 (`LICENSE`).
- **Pre-Registration Commit:** `FREEZE.md` committed prior to unblinding (`1a69c38`); R1 audited commit `e3d06d509df91d0c217182f8f063237b69218821` (Lead #49).
- **Canonical Determinism SHA-256:**
  - `data/mh370_debris_catalog.csv`: `cf06872b7a3a5d373d4e7dc85b569c2628da897eb6f8b2f6dc91202656e55328`
  - `results/control_swarm_summary.json`: `a17648ecd1947168a17823a36f06848d8b1e8114516e35a82e17b593177f542b`
  - `results/unblinded_mh370_results.json`: `c2b5afe0e3297bfdf8debb0c18dd13e004967ffdb567abeaf70d7e083aa194e4`

## Verified R1 Headline Numbers

### 1. Primary-Source Catalog Audit (Official Malaysian 2018 SIR Table 2.6A)
- **27-item official catalog** (Malaysian ICAO Annex 13 *MH370 Safety Investigation Report*, July 2018, Table 2.6A & Appendices 1.12A–1.12W):
  - **26/27** composite honeycomb sandwich panels (CFRP/GFRP/Fibreglass/Nomex)
  - **1/27** buoyant thermoplastic cabin trim bezel (Item 11)
  - **0/27** solid metallic fragments
- **Nested pre-registered catalog tiers:** Tier 1 (`N = 18`: Confirmed + Almost certain + Highly Likely), Tier 2 (`N = 20`: + Likely), Tier 3 (`N = 27`: all MOT items).

### 2. Exact Mathematical Non-Identifiability Theorem
- Under the forward observation filter $S(L) = \sigma((L - L_{50})/s_{\text{det}}) \cdot \exp(-L_w/L) \cdot (L/50)^{\beta_{\text{drift}}}$ multiplying $f_{\text{src}}(L) \propto L^{-\alpha}\exp(-L/L_c)$, shifting $(\alpha, \beta_{\text{drift}}) \mapsto (\alpha + \delta, \beta_{\text{drift}} + \delta)$ leaves Model B's log-likelihood **identically invariant to `< 1e-11`** (verified to `1.421e-14`).

### 3. Pre-Unblinding 6,000-Catalog Synthetic Control Swarm
- **3,000 planted catalogs** (1,200 High-Energy Dive + 1,200 Controlled Ditching + 600 Altitude Breakup; $N \in [20, 35]$) + **3,000 null/confounding controls** (1,000 neutral-source nulls, 1,000 extreme-selection confounding nulls, 1,000 label permutations).
- **Binary Dive vs Ditching ROC-AUC:** Model A `0.9560`, **Model B `0.9712` (WINNER)**, Model C `0.9654`.
- **Selection-bias correction:** Model A naive $\alpha$ bias = `-0.3564` (RMSE `0.5697`) vs Model B corrected bias = `+0.0187` (RMSE `0.3260`, `-42.8%` RMSE).
- **Null calibration:** Label-permutation AUC = `0.4998 ± 0.0121` (zero leakage); neutral-source null $\log_{10}\text{BF}_{12}$ SD = **`0.9744`** (`30.0%` FPR at $|\log_{10}\text{BF}_{12}| \ge 1.0$; `44.1%` under extreme unmodeled selection, SD = `1.2231`).
- **Pre-registered decisive threshold:** $|\log_{10}\text{BF}_{12}| \ge 2.0$ + 3-model sign agreement + 0% LOIO flip + selection-grid sign stability.

### 4. Unblinded Verdict: INCONCLUSIVE / NON-DECISIVE
- **Tier 1 (`N = 18`, Primary):** Model B `log10 BF_12 = -0.746` (`P(H1/H2/H3) = 0.085 / 0.472 / 0.444`), inside neutral-null 1-SD (`0.974`). Removing Item 1 (Right Flaperon) shifts to `-0.324`; $\pm 15\%$ photo-scaling MC 90% CI = `[-1.093, -0.496]`.
- **Tier 2 (`N = 20`, + Likely):** Model B `log10 BF_12 = -0.460` (`P = 0.131 / 0.377 / 0.492`); removing Item 1 shifts to `-0.004`.
- **Tier 3 (`N = 27`, All MOT Items):** Model B `log10 BF_12 = +0.121` (**flips sign**; `P = 0.252 / 0.191 / 0.557`).
- **Tier 1 Equivalent Diameter $L_{\text{eq}}$ (`N = 16`):** Model B `log10 BF_12 = +0.275` (**flips sign**; Model C flips from `-3.832` to `+2.064`).
- **Verbatim-Text-Only Items (`N = 11`):** Model B `log10 BF_12 = -0.154` (dead neutral).
- **2D Selection-Bias Sensitivity Surface (Tier 1):** `log10 BF_12` sweeps continuously from **`-5.005`** ($L_{50}=15\text{ cm}, \beta_{\text{drift}}=0.0$) through **`-1.124`** ($L_{50}=35, \beta_{\text{drift}}=0.50$) to **`+0.485`** ($L_{50}=45, \beta_{\text{drift}}=0.75$), proving fragment-size power laws alone cannot separate high-speed dive from controlled ditching.
