"""Compare reproduced statistical quantities against published values in Ahmadi Asl et al. (2026)."""

from __future__ import annotations

import pandas as pd

from .factorial import FactorialModelResult
from .rsm import BoundaryCrossCheckResult, RSMResult

# Published reference values from Wind Engineering (2026), DOI: 10.1177/0309524X261514304
PAPER_REFERENCE = [
    # Full factorial ANOVA (Table 5 & text)
    ("Factorial (full) model p-value", 0.077, 1e-3),
    ("Factorial (full) R2 (%)", 96.21, 0.01),
    ("Factorial (full) R2_adj (%)", 81.07, 0.01),
    ("Factorial ANOVA p(N)", 0.028, 1e-3),
    ("Factorial ANOVA p(L/r)", 0.054, 1e-3),
    ("Factorial ANOVA p(theta)", 0.075, 1e-3),
    ("Factorial ANOVA p(L/r x theta)", 0.062, 1e-3),
    # Reduced factorial model
    ("Reduced factorial model p-value", 0.0024, 1e-4),
    ("Reduced factorial R2 (%)", 85.38, 0.01),
    ("Reduced factorial R2_adj (%)", 75.63, 0.01),
    ("Reduced factorial R2_pred (%)", 53.79, 0.01),
    ("Reduced factorial coeff Intercept", 4.5216, 1e-4),
    ("Reduced factorial coeff I(N=8)", -0.6313, 1e-4),
    ("Reduced factorial coeff I(N=9)", -0.0613, 1e-4),
    ("Reduced factorial coeff I(N=12)", -0.2738, 1e-4),
    ("Reduced factorial coeff I(L/r=2)", 0.0138, 1e-4),
    ("Reduced factorial coeff I(theta=45)", -0.0175, 1e-4),
    ("Reduced factorial coeff I(L/r=2)*I(theta=45)", 0.4413, 1e-4),
    ("Reduced factorial p(L/r x theta)", 0.030, 1e-3),
    # Secondary responses
    ("Secondary response Vn model p-value", 0.118, 1e-3),
    ("Secondary response delta_V model p-value", 0.174, 1e-3),
    # Second-order RSM (17 supplementary runs, Table 6 & text)
    ("RSM model p-value", 0.0013, 1e-4),
    ("RSM R2 (%)", 94.49, 0.01),
    ("RSM R2_adj (%)", 87.41, 0.01),
    ("RSM R2_pred (%)", 68.67, 0.01),
    ("RSM SE (m/s)", 0.268, 1e-3),
    ("RSM coeff Intercept", 3.5578, 1e-4),
    ("RSM coeff x1", -0.0263, 1e-4),
    ("RSM coeff x2", 0.3265, 1e-4),
    ("RSM coeff x3", -0.2015, 1e-4),
    ("RSM coeff x1^2", 1.2226, 1e-4),
    ("RSM coeff x2^2", -0.1500, 1e-4),
    ("RSM coeff x3^2", 0.0117, 1e-4),
    ("RSM coeff x1*x2", 0.0500, 1e-4),
    ("RSM coeff x1*x3", 0.0125, 1e-4),
    ("RSM coeff x2*x3", -0.3388, 1e-4),
    ("RSM p(x1)", 0.790, 1e-3),
    ("RSM p(x2)", 0.006, 1e-3),
    ("RSM p(x3)", 0.049, 1e-3),
    ("RSM p(x2^2)", 0.364, 1e-3),
    ("RSM p(x3^2)", 0.942, 1e-3),
    ("RSM p(x1*x2)", 0.720, 1e-3),
    ("RSM p(x1*x3)", 0.928, 1e-3),
    ("RSM p(x2*x3)", 0.039, 1e-3),
    # RSM LOOCV & boundary cross-check
    ("RSM LOOCV MAE (m/s)", 0.321, 1e-3),
    ("RSM LOOCV RMSE (m/s)", 0.410, 1e-3),
    ("RSM LOOCV MAPE (%)", 7.87, 0.01),
    ("RSM boundary max Vp at (9,2,30) (m/s)", 5.520, 1e-3),
    ("RSM boundary cross-check difference (%)", 23.2, 0.1),
]


def verify_against_paper(
    fac_full: FactorialModelResult,
    fac_red: FactorialModelResult,
    secondary: dict[str, FactorialModelResult],
    rsm_res: RSMResult,
    cc_res: BoundaryCrossCheckResult,
) -> pd.DataFrame:
    """Return a verification DataFrame comparing reproduced values against published paper values."""
    red_p = fac_red.model.params
    red_pv = fac_red.model.pvalues
    rsm_p = rsm_res.coded_model.params
    rsm_pv = rsm_res.coded_model.pvalues

    reproduced = {
        "Factorial (full) model p-value": fac_full.model_p,
        "Factorial (full) R2 (%)": fac_full.r2 * 100.0,
        "Factorial (full) R2_adj (%)": fac_full.r2_adj * 100.0,
        "Factorial ANOVA p(N)": float(fac_full.anova_table.loc["C(N)", "PR(>F)"]),
        "Factorial ANOVA p(L/r)": float(fac_full.anova_table.loc["C(L_over_r)", "PR(>F)"]),
        "Factorial ANOVA p(theta)": float(fac_full.anova_table.loc["C(theta_deg)", "PR(>F)"]),
        "Factorial ANOVA p(L/r x theta)": float(fac_full.anova_table.loc["C(L_over_r):C(theta_deg)", "PR(>F)"]),
        "Reduced factorial model p-value": fac_red.model_p,
        "Reduced factorial R2 (%)": fac_red.r2 * 100.0,
        "Reduced factorial R2_adj (%)": fac_red.r2_adj * 100.0,
        "Reduced factorial R2_pred (%)": fac_red.r2_pred * 100.0,
        "Reduced factorial coeff Intercept": float(red_p["Intercept"]),
        "Reduced factorial coeff I(N=8)": float(red_p["C(N)[T.8]"]),
        "Reduced factorial coeff I(N=9)": float(red_p["C(N)[T.9]"]),
        "Reduced factorial coeff I(N=12)": float(red_p["C(N)[T.12]"]),
        "Reduced factorial coeff I(L/r=2)": float(red_p["C(L_over_r)[T.2.0]"]),
        "Reduced factorial coeff I(theta=45)": float(red_p["C(theta_deg)[T.45.0]"]),
        "Reduced factorial coeff I(L/r=2)*I(theta=45)": float(red_p["C(L_over_r)[T.2.0]:C(theta_deg)[T.45.0]"]),
        "Reduced factorial p(L/r x theta)": float(red_pv["C(L_over_r)[T.2.0]:C(theta_deg)[T.45.0]"]),
        "Secondary response Vn model p-value": secondary["Vn_ms"].model_p,
        "Secondary response delta_V model p-value": secondary["delta_V_ms"].model_p,
        "RSM model p-value": rsm_res.model_p,
        "RSM R2 (%)": rsm_res.r2 * 100.0,
        "RSM R2_adj (%)": rsm_res.r2_adj * 100.0,
        "RSM R2_pred (%)": rsm_res.r2_pred * 100.0,
        "RSM SE (m/s)": rsm_res.se_regression,
        "RSM coeff Intercept": float(rsm_p["Intercept"]),
        "RSM coeff x1": float(rsm_p["x1"]),
        "RSM coeff x2": float(rsm_p["x2"]),
        "RSM coeff x3": float(rsm_p["x3"]),
        "RSM coeff x1^2": float(rsm_p["I(x1 ** 2)"]),
        "RSM coeff x2^2": float(rsm_p["I(x2 ** 2)"]),
        "RSM coeff x3^2": float(rsm_p["I(x3 ** 2)"]),
        "RSM coeff x1*x2": float(rsm_p["x1:x2"]),
        "RSM coeff x1*x3": float(rsm_p["x1:x3"]),
        "RSM coeff x2*x3": float(rsm_p["x2:x3"]),
        "RSM p(x1)": float(rsm_pv["x1"]),
        "RSM p(x2)": float(rsm_pv["x2"]),
        "RSM p(x3)": float(rsm_pv["x3"]),
        "RSM p(x2^2)": float(rsm_pv["I(x2 ** 2)"]),
        "RSM p(x3^2)": float(rsm_pv["I(x3 ** 2)"]),
        "RSM p(x1*x2)": float(rsm_pv["x1:x2"]),
        "RSM p(x1*x3)": float(rsm_pv["x1:x3"]),
        "RSM p(x2*x3)": float(rsm_pv["x2:x3"]),
        "RSM LOOCV MAE (m/s)": rsm_res.loo_mae,
        "RSM LOOCV RMSE (m/s)": rsm_res.loo_rmse,
        "RSM LOOCV MAPE (%)": rsm_res.loo_mape_pct,
        "RSM boundary max Vp at (9,2,30) (m/s)": cc_res.rsm_predicted_vp,
        "RSM boundary cross-check difference (%)": cc_res.error_pct,
    }

    rows = []
    for metric, paper_val, tol in PAPER_REFERENCE:
        rep_val = reproduced[metric]
        diff = abs(rep_val - paper_val)
        rows.append(
            {
                "metric": metric,
                "paper": paper_val,
                "reproduced": rep_val,
                "abs_diff": diff,
                "tolerance": tol,
                "matched": diff <= tol,
            }
        )
    return pd.DataFrame(rows)
