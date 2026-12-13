# STATUS.md — LEADS.md #49 (`mh370_fragment_powerlaw`)

**Last Updated (UTC):** 2026-12-13T18:13Z  
**Status:** COMPLETE — Frozen (`1a69c38`), Controlled (6,000 catalogs), Unblinded (`dc34157`), Griefed, Fresh-Clone Bit-Identical Verified (`FRESH_CLONE_EXACT_MATCH_OK`, 8/8 pytest)  
**Social Embargo:** STRICTLY PRIVATE (no X/social/external posts).

---

## 1. Pre-Unblinding Control Swarm (M4, 6,000 Catalogs, 40.64s)
- **Planted Synthetic Catalogs (3,000):** 1,200 High-Energy Dive + 1,200 Controlled Ditching + 600 Altitude Breakup ($N \in [20, 35]$, randomized buoyancy/waterlogging/drift/beach-censoring selection).
- **Null / Confounding Controls (3,000):** 1,000 Neutral-Source Nulls ($\alpha=1.85, L_c=147\text{ cm}$) + 1,000 Extreme-Selection Confounding Nulls + 1,000 Label Permutations.
- **Binary Dive vs. Ditching Performance:**
  - **Model A (CSN Truncated Power-Law):** ROC-AUC = **0.9560**, Accuracy = **88.92%**, $\alpha$ bias = **$-0.3564$**, RMSE = **0.5697** *(LOST: severe downward censoring bias)*.
  - **Model B (Bayesian Selection-Corrected Hierarchical Fracture Model):** ROC-AUC = **0.9712**, Accuracy = **91.25%**, $\alpha$ bias = **$+0.0187$**, RMSE = **0.3260** ($-42.8\%$ RMSE vs Model A) *(WINNER)*.
  - **Model C (Multi-Crash Reference-Class Discriminant):** ROC-AUC = **0.9654**, Accuracy = **90.54%**, 3-way accuracy = **77.30%** *(LOST post-unblinding: unstable under $L_{\text{eq}}$ proxy switch and Tier-3 LOIO)*.
- **Null Calibration & Discriminability Bound:**
  - Label-permutation null AUC: **0.4998 ± 0.0121** (zero leakage).
  - Neutral-source null $\log_{10}\text{BF}_{12}$: mean **$+0.0424$**, SD **$0.9744$**, FPR at $|\log_{10}\text{BF}_{12}| \ge 1.0$ = **30.0%** (and **44.1%** under extreme unmodeled selection, SD = **1.2231**).
  - Wrong-direction strong error ($|\log_{10}\text{BF}_{12}| \ge 1.0$): **1.17%** (dive) / **2.17%** (ditching); Power to reach $|\log_{10}\text{BF}_{12}| \ge 1.0$: **74.83%** (dive) / **70.75%** (ditching).
  - **Pre-registered decisive threshold (`FREEZE.md`, commit `1a69c38`):** $|\log_{10}\text{BF}_{12}| \ge 2.0$ + 3-model sign agreement + 0% LOIO flip + selection-grid sign stability.

---

## 2. Unblinded Results on Official MOT 2018 MH370 Debris Catalog
**Primary-Source Audit:** 27/27 official MOT Table 2.6A items (Appendices 1.12A–1.12W): **26 composite honeycomb sandwich panels**, **1 buoyant thermoplastic trim**, **0 solid metallic pieces**.

| Dataset / Sensitivity | $N$ | Median $L$ (cm) | Model A $\hat{\alpha}_{\text{trunc}}$ ($x_{\min}=20$ / auto) | Model B $\log_{10}\text{BF}_{12}$ | Model B $P(H_1 / H_2 / H_3)$ | Model C $\text{log-odds}_{12}$ (LOIO flip) |
|---|---:|---:|---:|---:|---:|---:|
| **Tier 1 (Primary: Conf+AC+HL)** | 18 | 78.2 | 0.935 / 1.710 | **$-0.746$** | 0.085 / 0.472 / 0.444 | $-3.832$ (0.0%) |
| **Tier 2 (+ Likely)** | 20 | 67.5 | 0.991 / 2.360 | **$-0.460$** | 0.131 / 0.377 / 0.492 | $-2.408$ (0.0%) |
| **Tier 3 (All 27 MOT Items)** | 27 | 58.4 | 1.257 / 2.689 | **$+0.121$** | 0.252 / 0.191 / 0.557 | $-0.193$ (22.2%) |
| **Tier 1 Equiv. Diameter $L_{\text{eq}}$** | 16 | 55.4 | 1.428 / — | **$+0.275$** | 0.355 / 0.189 / 0.456 | $+2.064$ (flipped!) |
| **Verbatim-Text-Only Items** | 11 | 55.9 | 1.065 / — | **$-0.154$** | 0.223 / 0.318 / 0.458 | $-1.561$ |

- **Model A Distribution Shape (Tier 1, $x_{\min}=20\text{ cm}$):** Lognormal ($w_{\text{AICc}}=0.440$), Exponential ($0.263$), and Weibull ($k=1.56, \lambda=97.8\text{ cm}, w=0.229$) all outperform Truncated Power-Law ($w=0.067$, KS $p=0.161$; rejected on Tier 3 with $p=0.012$). Above CSN auto-$x_{\min}$ (39–51 cm), $\hat{\alpha}_{\text{trunc}}$ jumps to 1.71–2.69 (KS $p=0.81\text{–}0.95$) but Vuong tests vs Lognormal/Weibull/Exponential are all non-significant ($p \ge 0.14$).
- **Model B LOIO & Measurement Error (Tier 1):** Removing Item 1 (Right Flaperon) shifts $\log_{10}\text{BF}_{12}$ from $-0.746 \to -0.324$ (and on Tier 2 from $-0.460 \to -0.004$). $\pm 15\%$ photo-scaling MC 90% CI: $[-1.093, -0.496]$.
- **2D Selection-Bias Sensitivity Surface (Tier 1):** $\log_{10}\text{BF}_{12}$ sweeps continuously from **$-5.005$** ($L_{50}=15\text{ cm}, \beta_{\text{drift}}=0.0$) through **$-1.124$** ($L_{50}=35, \beta=0.50$) to **$+0.485$** ($L_{50}=45, \beta=0.75$), proving exact confounding with unobserved beach-censoring and drift-survival parameters.

## 3. Bottom-Line Scientific Conclusion
**INCONCLUSIVE / NON-DECISIVE ($|\log_{10}\text{BF}_{12}| \le 0.75 \ll 2.0$).** Once 100% buoyant-composite material filtering, beach-finder minimum-size censoring ($L_{50}$), and ocean-drift survival ($\beta_{\text{drift}}$) are modeled, the ~18–27 recovered MH370 debris sizes **cannot discriminate high-speed dive from controlled ditching or in-flight breakup**. Apparent "ditching" signals under naive fits are entirely driven by unmodeled small-fragment censoring ($< 35\text{ cm}$) and vanish or flip sign across $(L_{50}, \beta_{\text{drift}})$, catalog tier, and size proxy ($L_{\text{eq}}$).
