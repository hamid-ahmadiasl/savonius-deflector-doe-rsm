# Savonius Deflector DOE–RSM Companion Repository

[![DOI](https://img.shields.io/badge/DOI-10.1177%2F0309524X261514304-blue)](https://doi.org/10.1177/0309524X261514304)
[![License: MIT (Code)](https://img.shields.io/badge/Code%20License-MIT-green.svg)](LICENSE)
[![Data License: CC BY 4.0](https://img.shields.io/badge/Data%20License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

Paper companion repository for:

> **Hamid Ahmadi Asl, Kimia Sadat Farshneshani, and Paria Soleimani (2026).**
> *CFD-based design-space analysis of deflector parameters for driving-side flow control in a Savonius wind turbine using design of experiments and response surface methodology.*
> **Wind Engineering**, Vol. 0(0), pp. 1–18.
> DOI: [https://doi.org/10.1177/0309524X261514304](https://doi.org/10.1177/0309524X261514304) (Open Access, CC BY 4.0)

This repository provides the tidy 33-run CFD design table, reproducible statistical modeling (`statsmodels`), automated verification against **49 published metrics** from the paper (all matching to the last reported decimal place) and diagnostic and response-surface figures for the paper's factorial and quadratic Response Surface Methodology (RSM) analyses.

---

## Problem & Method Summary

External static deflectors around a Savonius wind turbine can redirect incoming wind toward the advancing (driving) blade and shield the returning blade, but their combined effect is nonlinear and governed by parameter interactions.

- **Design parameters:**
  - Deflector number, $N$: $\{5, 8, 9, 12\}$ in the initial factorial study; $\{5, 7, 9\}$ in the RSM refinement.
  - Normalized deflector length, $L/r$ (with rotor radius $r = 500\,\text{mm}$): $\{1, 2\}$ in the factorial study; $\{1, 1.5, 2\}$ in the RSM refinement.
  - Deflector installation angle relative to the local radial direction, $\theta$: $\{30^\circ, 45^\circ\}$ in the factorial study; $\{30^\circ, 37.5^\circ, 45^\circ\}$ in the RSM refinement.
- **Primary response ($V_p$):** Mean local driving-side flow velocity averaged across two sampling points near the driving blade.
- **Secondary responses ($V_n$, $\Delta V$):** Mean returning-side velocity ($V_n$) and local velocity difference ($\Delta V = V_p - V_n$).
- **Two-stage DOE–RSM workflow:**
  1. **16-run full-factorial design** (Table 3): ANOVA, main-effect & interaction analysis, and reduced regression model.
  2. **17-run augmented Box–Behnken-type supplementary design** (Table 4): second-order quadratic RSM in coded variables, LOOCV, and independent cross-check against the factorial database.

---

## CFD Setup Summary

Full ANSYS Fluent mesh and case/data files are **not** included in this repository; only the extracted velocity design table (`data/design_table.csv`) is shared.

| Parameter | Setting in Paper |
|---|---|
| Solver & formulation | ANSYS Fluent, 2D steady-state, stationary Savonius rotor |
| Turbulence model | SST $k\text{–}\omega$ |
| Rotor geometry | Diameter $D = 1000\,\text{mm}$ ($r = 500\,\text{mm}$); deflector inner reference at $600\,\text{mm}$ radius ($100\,\text{mm}$ clearance) |
| Computational domain | $55\,000\,\text{mm} \times 30\,000\,\text{mm}$ ($55D \times 30D$); $10D$ upstream, $45D$ downstream, $\pm 15D$ top/bottom |
| Boundary conditions | Uniform velocity inlet $U_\infty = 4\,\text{m/s}$; pressure outlet; wall boundaries on rotor, deflectors, and top/bottom walls (wind-tunnel-compatible confinement) |
| Mesh independence | Coarse / medium / fine global sizes $600 / 300 / 150\,\text{mm}$ (local $60 / 30 / 15\,\text{mm}$); fine mesh selected ($0.0086\%$ change in $V_p$ from medium to fine at $N=5, L/r=1, \theta=30^\circ$) |
| Convergence criteria | Velocity residuals $< 10^{-6}$, continuity & turbulence residuals stabilized ($\sim 10^{-5}$ to $10^{-4}$), and monitored sampling velocities plateaued |

---

## Reproduced Results

Running `python -m savonius_rsm.cli` checks **49/49** published quantities (full-factorial ANOVA, reduced factorial coefficients & $R^2$, secondary-response $p$-values, RSM coefficients & $p$-values, LOOCV errors, and the boundary cross-check). Key comparisons:

### 1. Initial 16-Run Full-Factorial & Reduced Models

| Metric | Paper | Reproduced |
|---|---:|---:|
| Full-factorial model $p$-value | 0.077 | 0.0771 |
| Full-factorial $R^2$ / $R^2_{\text{adj}}$ | 96.21% / 81.07% | 96.21% / 81.07% |
| ANOVA $p(N)$ / $p(L/r)$ / $p(\theta)$ / $p(L/r \times \theta)$ | 0.028 / 0.054 / 0.075 / 0.062 | 0.0282 / 0.0536 / 0.0751 / 0.0620 |
| Reduced factorial model $p$-value | 0.0024 | 0.0024 |
| Reduced factorial $R^2$ / $R^2_{\text{adj}}$ / $R^2_{\text{pred}}$ | 85.38% / 75.63% / 53.79% | 85.38% / 75.63% / 53.79% |
| Reduced factorial $L/r \times \theta$ coeff ($p$-value) | +0.4413 (0.030) | +0.4413 (0.0304) |
| Secondary responses full-factorial $p(V_n)$ / $p(\Delta V)$ | 0.118 / 0.174 | 0.1177 / 0.1744 |
| Highest directly simulated $V_p$ ($N=5, L/r=2, \theta=45^\circ$) | 5.015 m/s | 5.015 m/s |

![Factorial main effects and interaction](reports/figures/01_factorial_main_effects_interaction.png)

### 2. Second-Order Response Surface Model (17 Supplementary Runs)

Coded factors: $x_1 = (N - 7)/2$, $x_2 = (L/r - 1.5)/0.5$, $x_3 = (\theta - 37.5)/7.5$.

| Metric / Term | Paper | Reproduced |
|---|---:|---:|
| Model $p$-value | 0.0013 | 0.0013 |
| $R^2$ / $R^2_{\text{adj}}$ / $R^2_{\text{pred}}$ | 94.49% / 87.41% / 68.67% | 94.49% / 87.41% / 68.67% |
| Standard error of regression (SE) | ~0.268 m/s | 0.2679 m/s |
| LOOCV MAE / RMSE / MAPE | 0.321 m/s / 0.410 m/s / 7.87% | 0.3207 m/s / 0.4099 m/s / 7.87% |
| Intercept | +3.5578 | +3.5578 |
| $x_1$ ($p$) / $x_2$ ($p$) / $x_3$ ($p$) | -0.0263 (0.790) / +0.3265 (0.006) / -0.2015 (0.049) | -0.0263 (0.7896) / +0.3265 (0.0063) / -0.2015 (0.0490) |
| $x_1^2$ ($p$) / $x_2^2$ ($p$) / $x_3^2$ ($p$) | +1.2226 (<0.001) / -0.1500 (0.364) / +0.0117 (0.942) | +1.2226 (<0.0001) / -0.1500 (0.3644) / +0.0117 (0.9420) |
| $x_1 x_2$ ($p$) / $x_1 x_3$ ($p$) / $x_2 x_3$ ($p$) | +0.0500 (0.720) / +0.0125 (0.928) / -0.3388 (0.039) | +0.0500 (0.7199) / +0.0125 (0.9283) / -0.3388 (0.0393) |
| Bounded RSM max at $(N=9, L/r=2, \theta=30^\circ)$ | 5.520 m/s | 5.5201 m/s |

![RSM response surfaces](reports/figures/02_rsm_response_surfaces.png)

![RSM diagnostics](reports/figures/03_rsm_diagnostics.png)

---

## Repository Structure

```text
.
├── data/
│   ├── design_table.csv                         # Tidy 33-run 4 m/s CFD table (Tables 3 & 4)
│   └── README.md                                # Data dictionary & CC BY 4.0 provenance
├── notebooks/
│   └── 01_reproduce_rsm.ipynb                   # Executed end-to-end reproduction notebook
├── reports/
│   └── figures/                                 # Generated PNG figures embedded above
├── src/savonius_rsm/
│   ├── data.py                                  # Loader, schema checks, coded transforms
│   ├── factorial.py                             # Full & reduced factorial ANOVA + Vn, delta_V
│   ├── rsm.py                                   # Coded/uncoded RSM, LOOCV, bounded opt, cross-check
│   ├── verification.py                          # 49-metric reproduction check vs paper
│   ├── plotting.py                              # Publication-quality matplotlib figures
│   └── cli.py                                   # CLI entrypoint
├── tests/                                       # pytest test suite
├── .github/workflows/ci.yml                     # CPU GitHub Actions CI
├── CITATION.cff
├── LICENSE                                      # MIT (code) + CC BY 4.0 (paper data/figures)
├── pyproject.toml
└── requirements.txt
```

---

## How to Run

```bash
python -m venv .venv
source .venv/bin/activate
pip install -e ".[dev]"

# Reproduce all paper statistics and regenerate figures
python -m savonius_rsm.cli

# Run the test suite
pytest -v
```

Or open the executed notebook at [`notebooks/01_reproduce_rsm.ipynb`](notebooks/01_reproduce_rsm.ipynb).

---

## Citation

```bibtex
@article{ahmadiAsl2026savonius,
  author  = {Ahmadi Asl, Hamid and Farshneshani, Kimia Sadat and Soleimani, Paria},
  title   = {CFD-based design-space analysis of deflector parameters for driving-side flow control in a Savonius wind turbine using design of experiments and response surface methodology},
  journal = {Wind Engineering},
  year    = {2026},
  doi     = {10.1177/0309524X261514304},
  url     = {https://journals.sagepub.com/doi/10.1177/0309524X261514304}
}
```

## License

- **Code** (`src/`, `tests/`, `notebooks/`): [MIT License](LICENSE).
- **Dataset & derived figures** (`data/design_table.csv`, `reports/figures/`): [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), attributed to Ahmadi Asl, Farshneshani, and Soleimani (2026), *Wind Engineering*.
