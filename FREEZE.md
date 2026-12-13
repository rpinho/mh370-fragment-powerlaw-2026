# FREEZE.md — Pre-Registration Protocol (LEADS.md #49)

**Date Frozen (UTC):** 2026-12-13  
**Lane:** `mh370_fragment_powerlaw` (Strictly blind, clean-room; ZERO statistics run on real MH370 debris lengths prior to this commit.)

---

## 1. Scientific Question
Can the fragment-size distribution of the recovered MH370 floating debris catalog — after explicitly modeling buoyancy/material selection, perimeter waterlogging, ocean-transit biofouling survivability, and beach-finder minimum-size censoring — reliably discriminate between:
- **$H_1$ (High-Energy Steep Ocean Impact / Dive):** Calibrated to Swissair 111 / AF447 composite floating subpopulation & high-strain-rate Grady brittle fragmentation ($\alpha \sim \mathcal{N}(2.40, 0.35)$ on $[1.5, 4.0]$, $\ln L_c \sim \mathcal{N}(\ln 90\text{ cm}, 0.35)$).
- **$H_2$ (Controlled / Low-Angle Water Ditching):** Calibrated to Ethiopian 961 / US Airways 1549 low-strain-rate hydrodynamic breakup ($\alpha \sim \mathcal{N}(1.30, 0.35)$ on $[0.4, 2.2]$, $\ln L_c \sim \mathcal{N}(\ln 240\text{ cm}, 0.35)$).
- **$H_3$ (In-Flight Breakup at Altitude):** Calibrated to TWA 800 / MH17 aerodynamic/explosive breakup with broad/bimodal panel shedding ($\alpha \sim \mathcal{N}(1.85, 0.35)$ on $[1.0, 3.0]$, $\ln L_c \sim \mathcal{N}(\ln 170\text{ cm}, 0.40)$).

---

## 2. Frozen Primary-Source Debris Catalog (`data/mh370_debris_catalog.csv`)
All 27 items from **Table 2.6A** of the official Malaysian ICAO Annex 13 *MH370 Safety Investigation Report* (July 2018) and its official lab examination annexes (**Appendices 1.12A–1.12W**), downloaded directly from `mot.gov.my`.
- **Primary size variable:** Maximum linear dimension $L_{\max}$ (cm).
- **Material composition finding:** 26 of 27 items are composite honeycomb sandwich panels (CFRP/GFRP/Fibreglass/Nomex), 1 is a buoyant thermoplastic cabin trim bezel (Item 11), and **0 of 27** are solid metallic pieces.
- **Three pre-registered nested catalog tiers:**
  - **Tier 1 (Primary, $N = 18$):** Official status `Confirmed` (3) + `Almost certain` (7) + `Highly Likely` (8).
  - **Tier 2 (Expanded, $N = 20$):** Tier 1 + `Likely` (2: Items 7, 12).
  - **Tier 3 (Full MOT Catalog Sensitivity, $N = 27$):** All 27 cataloged items including `Not Identifiable` (7).
- **Measurement-error propagation:** 11 items have verbatim text measurements in official appendices; 16 items are scaled from official lab rulers / in-situ B777 photos (`ruler_photo` / `in_situ_photo`) and will be perturbed by $\pm 15\%$ log-normal measurement noise across 200 Monte Carlo replicates during unblinding.

---

## 3. Three Genuinely Independent Models (`src/models.py`)
1. **Model A (Clauset-Shalizi-Newman 2009 Frequentist Distribution Suite):**
   - Fits upper-truncated power-law ($x_{\max} = 300\text{ cm}$), pure power-law (with exact fixed-$x_{\min}$ MVUE $\hat{\alpha}_{\text{unb}} = 1 + (n-1)/\sum\ln(x/x_{\min})$), truncated lognormal, truncated Weibull (Grady), and shifted exponential (Mott) at both fixed $x_{\min} = 20\text{ cm}$ and CSN KS-minimizing $x_{\min}$.
   - Reports AICc weights, Vuong (1989) normalized LR tests, and $B = 1,000$ parametric bootstrap KS $p$-values.
2. **Model B (Selection-Corrected Bayesian Hierarchical Fracture Model):**
   - Explicit forward observation filter $S(L) = \sigma((L - L_{50})/s_{\text{det}}) \cdot \exp(-L_w/L) \cdot (L/50)^{\beta_{\text{drift}}}$ multiplying $f_{\text{src}}(L) \propto L^{-\alpha} \exp(-L/L_c)$.
   - Shared nuisance selection prior: $L_{50} \sim \text{LogNormal}(\ln 25, 0.35)$, $s_{\text{det}} \sim \text{LogNormal}(\ln 8, 0.30)$, $L_w \sim \text{LogNormal}(\ln 12, 0.40)$, $\beta_{\text{drift}} \sim \mathcal{N}(0.35, 0.25)$.
   - Exact quadrature normalization on 256 log-spaced grid points ($[5, 350]\text{ cm}$), $M = 4,096$ draws per hypothesis, reporting $\log_{10}\text{BF}_{12}$, $\log_{10}\text{BF}_{13}$, $\log_{10}\text{BF}_{23}$, equal-prior posteriors, and a 2D sensitivity grid over $(L_{50}, \beta_{\text{drift}})$.
3. **Model C (Multi-Crash Reference-Class Discriminant + LOIO Robustness):**
   - Non-parametric 5-feature order-statistic vector $(\text{med}(\ln L), \text{IQR}(\ln L), \ln(Q_{90}/Q_{50}), f_{L \ge 100\text{ cm}}, \hat{\alpha}_{\text{Hill}})$ with regularized covariance ($\lambda = 0.15$) trained on 3,000 forward-simulated reference-class catalogs.
   - Reports class posteriors, Mahalanobis out-of-distribution distances, and full Leave-One-Item-Out (LOIO) stability.

---

## 4. Pre-Unblinding Control Swarm Results & Pass Gates (`results/control_swarm_summary.json`)
Executed on M4 across **3,000 planted synthetic catalogs** (1,200 dive, 1,200 ditching, 600 breakup; $N \in [20, 35]$) and **3,000 null/confounding controls** (1,000 neutral-source nulls, 1,000 extreme-selection confounding nulls, 1,000 label permutations):
- **Gate 1 (Binary Dive vs Ditching ROC-AUC $\ge 0.90$):** **PASSED** — Model A = **0.9560**, Model B = **0.9712**, Model C = **0.9654**.
- **Gate 2 (Selection Correction Reduces $\alpha$ Bias & RMSE):** **PASSED** — Model A naive bias = **$-0.3564$** (RMSE = **0.5697**); Model B corrected bias = **$+0.0187$** (RMSE = **0.3260**, $-42.8\%$ RMSE).
- **Gate 3 (Label-Permutation Null AUC $= 0.50 \pm 0.03$):** **PASSED** — **0.4998 ± 0.0121**.
- **Gate 4 (Empirical Null-Calibrated Decision Threshold):**
  - The neutral-source null ($\alpha = 1.85, L_c = 147\text{ cm}$) gives $\text{SD}(\log_{10}\text{BF}_{12}) = 0.9744$ (FPR $= 30.0\%$ at $|\log_{10}\text{BF}_{12}| \ge 1.0$), and extreme unmodeled selection gives $\text{SD} = 1.2231$ (FPR $= 44.1\%$ at $|\log_{10}\text{BF}_{12}| \ge 1.0$).
  - **Pre-registered decisive claim threshold:** Only **$|\log_{10}\text{BF}_{12}| \ge 2.0$** ($\text{BF} \ge 100:1$) with **all 3 models agreeing in sign**, **LOIO class flip rate $= 0\%$**, and **sign stability across $L_{50} \in [15, 45]\text{ cm}$ and $\beta_{\text{drift}} \in [0.0, 0.7]$** qualifies as a decisive discrimination call. Anything weaker MUST be reported as **inconclusive / non-decisive under selection-bias & small-$N$ uncertainty**.
