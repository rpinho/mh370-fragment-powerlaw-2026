# GRIEF.md — Adversarial Referee Attack on Our Own Results (LEADS.md #49)

Written from the perspective of the harshest possible peer-review referee trying to tear down this study.

---

## Attack 1: "Your 27-Item Catalog Relies on Photo-Scaled Dimensions for 16 of 27 Items!"
- **Severity:** High.
- **Fact:** Only 11 of 27 items in the official MOT 2018 *Safety Investigation Report* Appendices 1.12A–1.12W state linear dimensions verbatim in text (and only 5 of 18 in Tier 1). The other 16 items were measured from ruler/tape-measure scales or in-situ B777 aircraft-matched photographs inside the official Appendix 1.12 PDFs (`ruler_photo` / `in_situ_photo`).
- **Response & Quantitative Test:**
  1. We propagated $\pm 15\%$ independent log-normal measurement noise across all photo-scaled items in 200 Monte Carlo replicates: Tier 1 Model B $\log_{10}\text{BF}_{12}$ stays tightly bounded in $[-1.093, -0.496]$ (median $-0.831$), never approaching the $|\log_{10}\text{BF}_{12}| \ge 2.0$ decisive threshold.
  2. Restricting strictly to the $N = 11$ verbatim-text-only items yields $\log_{10}\text{BF}_{12} = -0.154$ (dead neutral), reinforcing the exact same conclusion: **inconclusive**.
- **Residual Limitation:** True engineering CAD dimensions from Boeing/ATSB internal lab notes (not publicly released) could shift individual photo-scaled items by $\pm 10\text{–}20\%$, though this cannot rescue statistical power at $N = 18\text{–}27$.

## Attack 2: "You Omitted Post-2018 Madagascar Debris Finds (Items 28–33+)"
- **Severity:** Moderate.
- **Fact:** Our frozen catalog uses the 27 officially examined items in **Table 2.6A** of the July 2018 Malaysian Safety Investigation Report (Appendices 1.12A–1.12W). Roughly 6–9 additional composite fragments were recovered in Madagascar between 2018 and 2022 (mostly small-to-medium composite/interior panels, ~20–70 cm), which have never received formal ICAO Annex 13 lab reports.
- **Direction of Impact:** Almost all post-2018 finds are medium/small composite panels ($< 80\text{ cm}$), NOT intact 2+ meter control surfaces. Adding them would shift the median downward and push $\log_{10}\text{BF}_{12}$ **closer to zero or positive** (just as moving from Tier 1 to Tier 3 shifted $\log_{10}\text{BF}_{12}$ from $-0.746 \to +0.121$), further strengthening the conclusion that fragment sizes do **not** establish controlled ditching.

## Attack 3: "Your Reference Classes ($H_1, H_2, H_3$) Use Parametric Priors Rather Than Raw Piece-by-Piece CSVs from Swissair 111, AF447, and Ethiopian 961"
- **Severity:** High.
- **Fact:** Neither the TSB (Swissair 111), BEA (AF447), nor Ethiopian CAA (ET961) publicly released a machine-readable piece-by-piece length CSV for their floating composite debris subpopulations. Our hypothesis priors ($\alpha, L_c$) are therefore physics-calibrated from published summary counts/scales (Swissair 111: ~2M total pieces, extreme comminution; AF447: ~1,000 floating composite pieces; ET961: 3 intact fuselage sections + intact wings) and Grady/Weibull dynamic fragmentation theory.
- **Consequence:** Because the prior separation between $H_1$ ($\alpha \approx 2.4, L_c \approx 90\text{ cm}$) and $H_2$ ($\alpha \approx 1.3, L_c \approx 240\text{ cm}$) is already generous (nearly ideal), any *real-world overlap* between high-speed ocean impacts and asymmetric ditchings (such as ET961's violent wing-tip cartwheel breakup!) would make discriminability **even worse** than our simulated ROC-AUC = 0.9712. Thus our conclusion of non-discriminability on MH370 is **conservative** (an upper bound on what fragment sizes can tell us).

## Attack 4: "Model C Flipped Completely From Ditching ($P=0.71$) to Dive ($P=0.88$) When Switching From $L_{\max}$ to $L_{\text{eq}}$!"
- **Severity:** Fatal for Model C; validates our tournament selection of Model B.
- **Fact:** On Tier 1, Model C gave $\text{log-odds}_{12} = -3.832$ ($P_{\text{ditch}} = 0.707$) using $L_{\max}$, but flipped to $+2.064$ ($P_{\text{dive}} = 0.884$) using equivalent diameter $L_{\text{eq}} = \sqrt{L_{\max} W}$ (and collapsed to $-0.193$ with 22.2% LOIO flip rate on Tier 3).
- **Root Cause:** Model C's hard threshold feature $u_4 = \text{frac}(L \ge 100\text{ cm})$ is scale-sensitive: multiplying elongated panels by $\sqrt{W/L} \approx 0.65$ drops 4 of 6 panels below 100 cm, triggering a massive QDA score swing. Meanwhile, Model B shifted modestly ($-0.746 \to +0.275$) and stayed squarely inside the inconclusive band $|\log_{10}\text{BF}_{12}| < 1.0$ across **all** tiers and **both** size proxies.
- **Tournament Outcome:** **Model B wins**; Model A loses (severe $-0.356$ downward censoring bias in $\hat{\alpha}$); Model C loses (scale-proxy & Tier-3 LOIO instability).

## Attack 5: "Could You Be Missing a Signal in Fracture *Morphology* (Tension vs Compression / Seal-Pan Damage)?"
- **Severity:** Scope clarification (not a flaw in fragment-size modeling, but critical context).
- **Fact:** Fragment-size distributions discard mechanical fracture-surface evidence (e.g., the ATSB seal-pan impact analysis on Item 19 + Item 1 showing retracted flaps, or tension-overload fiber pull-out vs core crushing). Our negative/inconclusive result applies strictly to **fragment-size power-law / fracture-size statistics** — it shows that the *size distribution* of the ~18–27 recovered floating items cannot independently settle high-speed dive vs controlled ditching, and any claim that it does is confounded by $L_{50}$ beach censoring and $\beta_{\text{drift}}$ buoyancy/biofouling survival.
