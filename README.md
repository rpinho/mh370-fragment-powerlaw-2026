# MH370 Floating Debris Fragment-Size Power-Law & Selection-Bias Analysis (2026)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25164839.svg)](https://doi.org/10.5281/zenodo.25164839)

> **Policy Notice:** This archival open-science repository is under a **social embargo** (no X/social media promotion or external outreach). See [`LAUNCH_FACTS.md`](LAUNCH_FACTS.md).

A pre-registered statistical and physical test of whether the **Malaysia Airlines Flight 370 (MH370)** floating debris fragment-size distribution (27 official items from Table 2.6A of the July 2018 Malaysian ICAO Annex 13 *MH370 Safety Investigation Report*, Appendices 1.12A–1.12W) can discriminate between a **high-speed steep ocean impact ($H_1$)**, **controlled/low-angle water ditching ($H_2$)**, and **in-flight breakup at altitude ($H_3$)** once buoyancy/material filtering, perimeter waterlogging, ocean-drift survival, and beach-finder minimum-size censoring are explicitly modeled.

Three independent models — **Model A** (Clauset–Shalizi–Newman 2009 truncated power-law & competing distribution suite), **Model B** (Bayesian selection-corrected hierarchical fracture model), and **Model C** (multi-crash reference-class discriminant with LOIO robustness) — were pre-registered in [`FREEZE.md`](FREEZE.md) and calibrated on a **6,000-catalog synthetic control swarm** before unblinding.

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1) performed by AI agents; numbers reproduced from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Audit:** R1 **`VERDICT: ACCEPT`** (`8/8` pytest tests passing, primary-source MOT Table 2.6A & Appendix 1.12 audit, exact shift-invariance proof verified to `1.421e-14 < 1e-11`, quadrature & Monte Carlo convergence checks, fresh-clone reproducibility verified — see [`REFEREE_R1.md`](REFEREE_R1.md)).

---

## Headline Scientific Findings

1. **100% Buoyant Material Filtering in the Official MOT Catalog (`27/27` Items):**
   Direct audit of Table 2.6A and Appendices 1.12A–1.12W confirms **`26/27` composite honeycomb sandwich panels**, **`1/27` buoyant thermoplastic cabin trim** (Item 11), and **`0/27` solid metallic fragments**. The recovered catalog is a heavily buoyancy-filtered subpopulation, not a random sample of aircraft fracture debris.
2. **Exact Mathematical Non-Identifiability Theorem:**
   Under the forward observation filter $S(L) = \sigma((L - L_{50})/s_{\text{det}}) \cdot \exp(-L_w/L) \cdot (L/50)^{\beta_{\text{drift}}}$ multiplying $f_{\text{src}}(L) \propto L^{-\alpha}\exp(-L/L_c)$, shifting $(\alpha, \beta_{\text{drift}}) \mapsto (\alpha + \delta, \beta_{\text{drift}} + \delta)$ leaves Model B's log-likelihood **invariant to `< 1e-11`** (verified numerically to `1.421e-14`). Without independent external constraints on ocean-drift size-dependent survival ($\beta_{\text{drift}}$), source power-law slope ($\alpha$) is mathematically confounded.
3. **6,000-Catalog Pre-Unblinding Control Swarm & Model Tournament:**
   Across 3,000 planted catalogs and 3,000 null/confounding controls, **Model B wins** (`ROC-AUC = 0.9712`, $\alpha$ bias `+0.0187`, RMSE `0.3260`, `-42.8%` RMSE vs Model A's `-0.3564` downward censoring bias). Neutral-source nulls yield $\text{SD}(\log_{10}\text{BF}_{12}) = 0.9744$ (`30.0%` FPR at $|\log_{10}\text{BF}_{12}| \ge 1.0$; `44.1%` under extreme unmodeled selection), justifying the pre-registered decisive threshold of $|\log_{10}\text{BF}_{12}| \ge 2.0$.
4. **Unblinded Verdict — INCONCLUSIVE / NON-DECISIVE:**
   - **Tier 1 (`N = 18`, Confirmed + Almost certain + Highly Likely):** Model B $\log_{10}\text{BF}_{12} = \mathbf{-0.746}$ (`P(H1/H2/H3) = 0.085 / 0.472 / 0.444`), well inside the neutral-null 1-SD (`0.974`). Removing Item 1 (Right Flaperon) shifts it to `-0.324`; $\pm 15\%$ photo-scaling MC 90% CI is `[-1.093, -0.496]`.
   - **Tier 2 (`N = 20`, + Likely):** $\log_{10}\text{BF}_{12} = \mathbf{-0.460}$ (`-0.004` without Item 1).
   - **Tier 3 (`N = 27`, All MOT Items):** **flips sign** to $\log_{10}\text{BF}_{12} = \mathbf{+0.121}$.
   - **Tier 1 Equivalent Diameter $L_{\text{eq}}$ (`N = 16`):** **flips sign** to $\log_{10}\text{BF}_{12} = \mathbf{+0.275}$ (Model C flips violently from `-3.832` to `+2.064`).
   - **2D Selection-Bias Surface (Tier 1):** $\log_{10}\text{BF}_{12}$ sweeps continuously from **`-5.005`** ($L_{50}=15\text{ cm}, \beta_{\text{drift}}=0.0$) through **`-1.124`** ($L_{50}=35, \beta_{\text{drift}}=0.50$) to **`+0.485`** ($L_{50}=45, \beta_{\text{drift}}=0.75$).
   - **Conclusion:** Fragment-size power laws alone **cannot** separate a high-speed dive from a controlled ditching or in-flight breakup.

---

## Summary Table (Unblinded Official MOT 2018 Catalog)

| Dataset / Sensitivity | $N$ | Median $L$ (cm) | Model A $\hat{\alpha}_{\text{trunc}}$ ($x_{\min}=20$ / auto) | Model B $\log_{10}\text{BF}_{12}$ | Model B $P(H_1 / H_2 / H_3)$ | Model C $\text{log-odds}_{12}$ (LOIO flip) |
|---|---:|---:|---:|---:|---:|---:|
| **Tier 1 (Primary: Conf+AC+HL)** | 18 | 78.2 | 0.935 / 1.710 | **$-0.746$** | 0.085 / 0.472 / 0.444 | $-3.832$ (0.0%) |
| **Tier 2 (+ Likely)** | 20 | 67.5 | 0.991 / 2.360 | **$-0.460$** | 0.131 / 0.377 / 0.492 | $-2.408$ (0.0%) |
| **Tier 3 (All 27 MOT Items)** | 27 | 58.4 | 1.257 / 2.689 | **$+0.121$** | 0.252 / 0.191 / 0.557 | $-0.193$ (22.2%) |
| **Tier 1 Equiv. Diameter $L_{\text{eq}}$** | 16 | 55.4 | 1.428 / — | **$+0.275$** | 0.355 / 0.189 / 0.456 | $+2.064$ (flipped) |
| **Verbatim-Text-Only Items** | 11 | 55.9 | 1.065 / — | **$-0.154$** | 0.223 / 0.318 / 0.458 | $-1.561$ |

---

## Key Caveats & Limitations

See [`ASSUMPTIONS.md`](ASSUMPTIONS.md) for mathematical derivations and [`GRIEF.md`](GRIEF.md) for five adversarial referee attacks:
- **Photo-scaled measurements:** 11/27 items have verbatim text measurements in official appendices; 16/27 are scaled from official lab rulers / in-situ photographs. Propagating $\pm 15\%$ log-normal noise yields 90% CI `[-1.093, -0.496]`, and restricting to verbatim-text-only items yields `-0.154`.
- **Scope boundary:** This negative/inconclusive result applies strictly to *fragment-size distributions* — not to mechanical fracture morphology (e.g., ATSB seal-pan impact analysis showing retracted outboard flaps).

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                  # Mathematical proofs & physical assumption audit
├── CITATION.cff                    # Machine-readable citation metadata
├── FREEZE.md                       # Pre-unblinding freeze (commit 1a69c38)
├── GRIEF.md                        # Adversarial referee self-critique (5 attacks)
├── LAUNCH_FACTS.md                 # Verified R1 headline receipt & social embargo notice
├── LICENSE                         # CC-BY-4.0 license
├── REFEREE_R1.md                   # Blind CLEAN_ROOM R1 audit (VERDICT: ACCEPT)
├── STATUS.md                       # Control swarm, unblinded tables & verification log
├── pyproject.toml                  # Python dependencies & pytest configuration
├── data/
│   └── mh370_debris_catalog.csv    # Official 27-item MOT 2018 Table 2.6A debris catalog
├── results/
│   ├── control_swarm_summary.json  # 6,000-catalog synthetic & null control swarm output
│   └── unblinded_mh370_results.json# Unblinded MH370 Tier 1-3, LOIO, MC & 2D surface output
├── src/
│   ├── __init__.py
│   ├── models.py                   # Models A, B, C + selection filter + exact quadrature
│   ├── control_swarm.py            # 6,000-catalog pre-unblinding control swarm
│   └── unblind_mh370.py            # End-to-end unblinding & sensitivity pipeline
└── tests/
    └── test_models.py              # 8 permanent mathematical, calibration & regression tests
```

---

## Reproducing From Scratch

Requires Python `>= 3.11`, `numpy`, `scipy`, and `pytest` (declared in `pyproject.toml`).

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pytest

# 1. Run all 8 permanent mathematical, calibration, and regression tests
python -m pytest -v

# 2. Reproduce unblinded MH370 results (Tier 1-3, LOIO, photo-noise MC, 2D selection grid)
python -m src.unblind_mh370

# 3. (Optional) Re-run full 6,000-catalog synthetic control swarm (~40s on Apple Silicon)
python -m src.control_swarm
```

---

## License

Released under [CC-BY-4.0](LICENSE).

---

## Citation

```bibtex
@software{pinho_2026_mh370_fragment_powerlaw,
  author       = {Pinho, Ricardo},
  title        = {{Selection-Corrected Fragment-Size Analysis of the Official MH370 Floating Debris Catalog}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25164839},
  url          = {https://doi.org/10.5281/zenodo.25164839}
}
```
