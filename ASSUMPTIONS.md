# ASSUMPTIONS.md — Mathematical Proofs & Concrete Counterexamples (LEADS.md #49)

Every implicit assumption in the fragment-size power-law & buoyancy-selection-corrected fracture analysis is listed below with either a **mathematical proof**, a **numerical verification**, or a **concrete counterexample** showing where it breaks.

---

## Assumption 1: Floating-Honeycomb vs. Sinking-Metal Material Selection Bias
- **Statement:** Recovered beach debris from a deep-ocean aviation crash (depth ~3–5 km, 16–36+ months drift) is a representative subsample of the airframe's total impact fragment-size distribution.
- **Verdict:** **FALSE — Concrete Counterexample & Structural Proof.**
- **Proof / Physics:**
  - A Boeing 777-200ER empty airframe (~138,100 kg) is ~70% aluminum alloy ($\rho \approx 2.70\text{ g/cm}^3$), ~11% composite (CFRP/GFRP, solid skin $\rho \approx 1.55\text{ g/cm}^3$, honeycomb sandwich panels $\rho_{\text{eff}} \approx 0.15\text{–}0.55\text{ g/cm}^3$), ~7% steel ($\rho \approx 7.85\text{ g/cm}^3$), and ~7% titanium ($\rho \approx 4.43\text{ g/cm}^3$) plus cabin interior foam/plastics.
  - Seawater density is $\rho_w \approx 1.027\text{ g/cm}^3$. Every solid metallic fragment (aluminum fuselage skin, wing spars, ribs, titanium landing gear, steel engine shafts) has $\rho > 2.6 \rho_w$ and sinks immediately to the ~4,000 m seafloor.
  - **Only** closed-cell or Nomex/fiberglass honeycomb-core composite sandwich panels (control surfaces, flap track fairings, wing-to-body fairings, engine cowling acoustic panels, cabin interior laminate panels) have $\rho_{\text{eff}} < \rho_w$ and survive multi-year Indian Ocean transit.
  - **Consequence:** Any recovered beach catalog samples **strictly the buoyant composite-honeycomb subpopulation** ($\lesssim 5\text{–}10\%$ of structural mass), which fractures in a **brittle-laminate / delamination / core-shear mode**, NOT the ductile plastic-tearing mode of aluminum fuselage rings (where Mott's exponential law applies).
  - **Mitigation in this lane:** All three models and all reference-class benchmarks (AF447 floating composite catalog, Swissair 111 composite subpopulation, Ethiopian 961 composite surfaces) are conditioned strictly on the **buoyant composite/honeycomb subpopulation**, never mixing metallic seafloor counts with floating surface counts.

---

## Assumption 2: Exact Identifiability of Latent Power-Law Exponent $\alpha$ Under Size-Dependent Ocean-Drift Survival
- **Statement:** The latent fracture power-law exponent $\alpha$ can be uniquely identified from observed beach fragment lengths $L_1, \dots, L_n$ without an external physical prior on size-dependent ocean-drift survival.
- **Verdict:** **FALSE — Exact Mathematical Counterexample (Non-Identifiability Theorem).**
- **Proof:**
  Suppose the latent source fracture distribution has power-law tail $f_{\text{src}}(L) \propto L^{-\alpha} e^{-L/L_c}$ and ocean-drift biofouling/thickness survival scales as a power law $S_{\text{drift}}(L) \propto (L / L_0)^{\beta_{\text{drift}}}$. Then the observed density is:
  $$p_{\text{obs}}(L \mid \alpha, \beta_{\text{drift}}, \dots) \propto L^{-(\alpha - \beta_{\text{drift}})} \exp\!\left(-\frac{L}{L_c} - \frac{L_w}{L}\right) \sigma\!\left(\frac{L - L_{50}}{s_{\text{det}}}\right).$$
  For **any** shift $\delta \in \mathbb{R}$, the parameter transformation
  $$(\alpha, \beta_{\text{drift}}) \longmapsto (\alpha + \delta,\; \beta_{\text{drift}} + \delta)$$
  leaves $p_{\text{obs}}(L)$ **identically invariant** for all $L > 0$, hence leaves the likelihood $\mathcal{L}(\mathbf{L}_{\text{obs}})$ identically invariant to machine precision ($|\Delta \ln \mathcal{L}| = 0$, verified permanently in `tests/test_models.py::test_exact_alpha_beta_identifiability_degeneracy_in_model_b`).
- **Consequence:** Only the **effective exponent** $\alpha_{\text{eff}} = \alpha - \beta_{\text{drift}}$ is data-identifiable from the power-law slope alone. Separating $\alpha$ from $\beta_{\text{drift}}$ relies strictly on:
  1. The upper exponential cutoff $L_c$ (which is NOT degenerate with $\beta_{\text{drift}}$), and
  2. An external physical prior on $\beta_{\text{drift}}$ (from CSIRO/Griffin 2017 biofouling & panel-thickness reserve-buoyancy physics).
- **Mitigation:** Model B explicitly marginalizes over $\beta_{\text{drift}} \sim \mathcal{N}(0.35, 0.25)$ AND reports a full 2D sensitivity surface of $\log_{10} \text{BF}_{12}$ over $(\beta_{\text{drift}}, L_{50})$.

---

## Assumption 3: Small-$N$ Power-Law Tail MLE Bias ($N \approx 20\text{–}33$)
- **Statement:** The standard Clauset-Shalizi-Newman (2009) continuous power-law MLE $\hat{\alpha}_{\text{MLE}} = 1 + n / \sum_{i=1}^n \ln(x_i / x_{\min})$ is unbiased at $N \approx 25$.
- **Verdict:** **FALSE — Exact Analytical Proof & Permanent Regression Test.**
- **Proof:**
  For $X_1, \dots, X_n \stackrel{\text{i.i.d.}}{\sim} \text{Pareto}(\alpha, x_{\min})$ with fixed $x_{\min}$, each $Y_i = \ln(X_i / x_{\min}) \sim \text{Exp}(\text{rate} = \alpha - 1)$, so $S = \sum_{i=1}^n Y_i \sim \text{Gamma}(n, \alpha - 1)$. By the inverse-Gamma expectation identity:
  $$\mathbb{E}\!\left[\frac{1}{S}\right] = \frac{\alpha - 1}{n - 1} \quad (n > 1).$$
  Therefore:
  $$\mathbb{E}[\hat{\alpha}_{\text{MLE}}] = 1 + \frac{n}{n - 1}(\alpha - 1) = \alpha + \frac{\alpha - 1}{n - 1} > \alpha.$$
  At $n = 25, \alpha = 2.5$, the MLE has positive bias $+1.5/24 = +0.0625$ (and $+0.15$ when $n_{\text{tail}} = 11$). The exact minimum-variance unbiased estimator (MVUE) for fixed $x_{\min}$ is $\hat{\alpha}_{\text{unb}} = 1 + (n - 1)/S$, while if $x_{\min}$ is estimated as $x_{(1)}$ then $S \sim \text{Gamma}(n-1, \alpha-1)$ and the MVUE is $1 + (n-2)/S$.
  *(Verified in `tests/test_models.py::test_small_n_pure_powerlaw_mle_positive_bias_and_unbiased_correction`.)*
- **Additional Upper-Truncation Bias:** Because a Boeing 777 has no buoyant composite panel larger than $x_{\max} \approx 270\text{–}300\text{ cm}$, fitting an **untruncated** Pareto to a physically upper-truncated power-law systematically **overestimates** $\alpha$ (steepening the fitted tail to explain the absence of $L > 300\text{ cm}$ pieces). Model A therefore uses the **upper-truncated power-law** on $[x_{\min}, 300\text{ cm}]$ as its primary CSN estimator.

---

## Assumption 4: Beach-Finder Minimum-Size Censoring & Perimeter Waterlogging
- **Statement:** A naive power-law fit down to $x_{\min} = 20\text{ cm}$ recovers the true fracture exponent $\alpha$ even if small composite fragments ($< 30\text{–}50\text{ cm}$) are under-detected on beaches or sink from edge waterlogging.
- **Verdict:** **FALSE — Concrete Counterexample.**
- **Counterexample (`tests/test_models.py::test_beach_censoring_biases_naive_csn_downward`):**
  Simulate $N = 2,000$ fragments from a steep high-energy dive ($\alpha = 2.5, L_c = 500\text{ cm}$) filtered by beach-finder censoring $L_{50} = 45\text{ cm}, s_{\text{det}} = 8\text{ cm}$ and perimeter waterlogging $L_w = 10\text{ cm}$. A naive truncated power-law fit from $x_{\min} = 20\text{ cm}$ recovers $\hat{\alpha}_{\text{naive}} < 2.0$ (a downward bias of $> 0.5$ in $\alpha$!), making a **high-energy dive look like a controlled ditching**!
- **Mitigation:** Model B explicitly models both logistic beach censoring $S_{\text{beach}}(L)$ and perimeter waterlogging $\exp(-L_w / L)$ and integrates over their uncertainty; Model A additionally reports CSN auto-selected $x_{\min}$ (which pushes $x_{\min}$ above the censored turnover) alongside fixed $x_{\min} = 20\text{ cm}$.

---

## Assumption 5: Characteristic Length Proxy ($L_{\max}$ vs Equivalent Diameter $L_{\text{eq}}$ vs Mass)
- **Statement:** Fragment-size inference is insensitive to whether size is measured as maximum linear dimension $L_{\max}$, equivalent circular diameter $L_{\text{eq}} = \sqrt{L_{\max} \cdot W}$, or mass $m$.
- **Verdict:** **APPROXIMATELY TRUE for power-law exponent if aspect ratio is scale-invariant; FAILS if aspect ratio scales with $L$ (e.g., elongated flaps/fairings).**
- **Proof:**
  If width $W = \kappa L_{\max}$ with constant aspect ratio $\kappa$, then $L_{\text{eq}} = \sqrt{\kappa} L_{\max}$, which multiplies all lengths by a constant $\sqrt{\kappa}$ and leaves the power-law exponent $\alpha$ strictly invariant (though it shifts $L_c \mapsto \sqrt{\kappa} L_c$). If instead aspect ratio varies systematically with size ($W \propto L^{\gamma}$, $\gamma \ne 1$), then $L_{\text{eq}} \propto L^{(1+\gamma)/2}$, transforming $\alpha_{L_{\text{eq}}} = 1 + \frac{2(\alpha_{L_{\max}} - 1)}{1 + \gamma}$.
- **Mitigation:** Primary metric is frozen in `FREEZE.md` as $L_{\max}$ (cm) because every official MOT/ATSB report states maximum linear dimension, while width is omitted for several irregular fragments. A sensitivity run using $L_{\text{eq}} = \sqrt{L_{\max} W}$ on the subset with both dimensions recorded is reported alongside the primary result.

---

## Assumption 6: Fragment Independence & Non-Duplication
- **Statement:** The ~27–33 cataloged MH370 debris items are independent draws from the fracture-size distribution.
- **Verdict:** **PARTIALLY VIOLATED — Must Be Tested via Subset Sensitivity.**
- **Failure Mode:**
  1. Several items in the official 27-item MOT catalog are classified as "Unidentifiable" / "Not from B777" (marine composite debris of unknown origin, e.g., Items 13, 14, 17, 21, 23, 24, 25). Including non-MH370 marine litter contaminates the sample.
  2. Two separate items can originate from the same parent sub-assembly (e.g., Items 2 and 27 are both from Right Wing No. 7 Flap Support Fairing; Items 9 and 15 are wing trailing-edge panels).
- **Mitigation:** `FREEZE.md` pre-registers **three nested catalog tiers** analyzed identically:
  - **Tier 1 (Strict Confirmed + Almost Certain + Highly Likely MH370):** Official MOT/ATSB items positively linked to 9M-MRO / Boeing 777.
  - **Tier 2 (All Likely + Above):** Adds "Likely" items (e.g. Items 7, 12).
  - **Tier 3 (Full Official 27-Item Catalog):** All 27 MOT-cataloged items with recorded dimensions (sensitivity check against identification bias).
  Plus **Leave-One-Item-Out (LOIO)** robustness across every single item!
