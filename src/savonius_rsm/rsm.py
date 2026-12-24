"""Second-order Response Surface Methodology (coded & uncoded), diagnostics, and optimization."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy.optimize import minimize

from .data import from_coded


@dataclass
class RSMResult:
    coded_model: object
    uncoded_model: object
    anova_table: pd.DataFrame
    coefficients_table: pd.DataFrame
    model_f: float
    model_p: float
    r2: float
    r2_adj: float
    r2_pred: float
    se_regression: float
    pure_error_df: int
    lack_of_fit_note: str
    loo_predictions: np.ndarray
    loo_residuals: np.ndarray
    loo_mae: float
    loo_rmse: float
    loo_mape_pct: float


@dataclass
class RSMOptimizationResult:
    coded_x: tuple[float, float, float]
    natural_params: dict[str, float]
    predicted_vp: float


@dataclass
class BoundaryCrossCheckResult:
    params: dict[str, float]
    rsm_predicted_vp: float
    cfd_actual_vp: float
    error_ms: float
    error_pct: float
    box_12_df: pd.DataFrame
    box_12_rmse: float
    box_12_mae: float
    box_12_mape_pct: float


def fit_quadratic_rsm(rsm_df: pd.DataFrame) -> RSMResult:
    """Fit the full quadratic response-surface model on the 17 supplementary CFD runs."""
    coded_formula = (
        "Vp_ms ~ x1 + x2 + x3 "
        "+ I(x1 ** 2) + I(x2 ** 2) + I(x3 ** 2) "
        "+ x1:x2 + x1:x3 + x2:x3"
    )
    uncoded_formula = (
        "Vp_ms ~ N + L_over_r + theta_deg "
        "+ I(N ** 2) + I(L_over_r ** 2) + I(theta_deg ** 2) "
        "+ N:L_over_r + N:theta_deg + L_over_r:theta_deg"
    )

    coded_model = smf.ols(coded_formula, data=rsm_df).fit()
    uncoded_model = smf.ols(uncoded_formula, data=rsm_df).fit()
    anova = sm.stats.anova_lm(coded_model, typ=2)

    # Count replicated configurations (pure-error degrees of freedom)
    n_total = len(rsm_df)
    n_unique = len(rsm_df[["x1", "x2", "x3"]].drop_duplicates())
    pure_error_df = n_total - n_unique
    if pure_error_df == 0:
        lof_note = "Single center point; 17 distinct deterministic CFD runs, pure-error df = 0."
    else:
        lof_note = f"Pure-error df = {pure_error_df} available from replicated runs."

    y = rsm_df["Vp_ms"].to_numpy()
    infl = coded_model.get_influence()
    loo_resid = np.asarray(infl.resid_press, dtype=float)
    loo_pred = y - loo_resid

    press = float(np.sum(loo_resid ** 2))
    sst = float(np.sum((y - np.mean(y)) ** 2))
    r2_pred = 1.0 - press / sst

    loo_mae = float(np.mean(np.abs(loo_resid)))
    loo_rmse = float(np.sqrt(np.mean(loo_resid ** 2)))
    loo_mape_pct = float(np.mean(np.abs(loo_resid) / y) * 100.0)

    term_labels = {
        "Intercept": "Intercept",
        "x1": "x1",
        "x2": "x2",
        "x3": "x3",
        "I(x1 ** 2)": "x1^2",
        "I(x2 ** 2)": "x2^2",
        "I(x3 ** 2)": "x3^2",
        "x1:x2": "x1*x2",
        "x1:x3": "x1*x3",
        "x2:x3": "x2*x3",
    }
    coeff_df = pd.DataFrame(
        {
            "term": [term_labels.get(k, k) for k in coded_model.params.index],
            "coefficient": coded_model.params.values,
            "std_err": coded_model.bse.values,
            "t_value": coded_model.tvalues.values,
            "p_value": coded_model.pvalues.values,
        }
    )

    return RSMResult(
        coded_model=coded_model,
        uncoded_model=uncoded_model,
        anova_table=anova,
        coefficients_table=coeff_df,
        model_f=float(coded_model.fvalue),
        model_p=float(coded_model.f_pvalue),
        r2=float(coded_model.rsquared),
        r2_adj=float(coded_model.rsquared_adj),
        r2_pred=float(r2_pred),
        se_regression=float(np.sqrt(coded_model.mse_resid)),
        pure_error_df=pure_error_df,
        lack_of_fit_note=lof_note,
        loo_predictions=loo_pred,
        loo_residuals=loo_resid,
        loo_mae=loo_mae,
        loo_rmse=loo_rmse,
        loo_mape_pct=loo_mape_pct,
    )


def predict_rsm_coded(rsm_result: RSMResult, x1: np.ndarray, x2: np.ndarray, x3: np.ndarray) -> np.ndarray:
    """Evaluate the fitted coded RSM at arrays (x1, x2, x3)."""
    p = rsm_result.coded_model.params
    return (
        p["Intercept"]
        + p["x1"] * x1
        + p["x2"] * x2
        + p["x3"] * x3
        + p["I(x1 ** 2)"] * (x1 ** 2)
        + p["I(x2 ** 2)"] * (x2 ** 2)
        + p["I(x3 ** 2)"] * (x3 ** 2)
        + p["x1:x2"] * (x1 * x2)
        + p["x1:x3"] * (x1 * x3)
        + p["x2:x3"] * (x2 * x3)
    )


def optimize_rsm_in_bounds(rsm_result: RSMResult) -> RSMOptimizationResult:
    """Maximize the fitted quadratic RSM within the coded box [-1, 1]^3 via multi-start L-BFGS-B."""
    def neg_objective(x: np.ndarray) -> float:
        return -float(predict_rsm_coded(rsm_result, x[0], x[1], x[2]))

    best_val = -np.inf
    best_x = np.zeros(3)
    bounds = [(-1.0, 1.0), (-1.0, 1.0), (-1.0, 1.0)]
    for s1 in (-1.0, 0.0, 1.0):
        for s2 in (-1.0, 0.0, 1.0):
            for s3 in (-1.0, 0.0, 1.0):
                res = minimize(neg_objective, x0=np.array([s1, s2, s3]), bounds=bounds, method="L-BFGS-B")
                val = -float(res.fun)
                if val > best_val:
                    best_val = val
                    best_x = res.x.copy()

    return RSMOptimizationResult(
        coded_x=(float(best_x[0]), float(best_x[1]), float(best_x[2])),
        natural_params=from_coded(best_x[0], best_x[1], best_x[2]),
        predicted_vp=float(best_val),
    )


def cross_check_boundary(rsm_result: RSMResult, fac_df: pd.DataFrame) -> BoundaryCrossCheckResult:
    """Cross-check the RSM boundary maximum against Factorial Run 13 (N=9, L/r=2, theta=30 deg)
    and evaluate RSM predictions on all 12 independent factorial points inside [5,9] x [1,2] x [30,45].
    """
    opt = optimize_rsm_in_bounds(rsm_result)
    target = fac_df[
        (fac_df["N"] == round(opt.natural_params["N"]))
        & np.isclose(fac_df["L_over_r"], opt.natural_params["L_over_r"])
        & np.isclose(fac_df["theta_deg"], opt.natural_params["theta_deg"])
    ]
    if len(target) != 1:
        raise ValueError("Expected exactly one matching factorial cross-check row.")
    actual_vp = float(target.iloc[0]["Vp_ms"])
    err = opt.predicted_vp - actual_vp
    err_pct = (err / actual_vp) * 100.0

    # Evaluate across all 12 factorial runs inside the RSM box [5, 9]
    in_box = fac_df[(fac_df["N"] >= 5) & (fac_df["N"] <= 9)].copy().reset_index(drop=True)
    in_box["rsm_pred_vp"] = predict_rsm_coded(
        rsm_result,
        in_box["x1"].to_numpy(),
        in_box["x2"].to_numpy(),
        in_box["x3"].to_numpy(),
    )
    in_box["rsm_err_ms"] = in_box["rsm_pred_vp"] - in_box["Vp_ms"]
    box_rmse = float(np.sqrt(np.mean(in_box["rsm_err_ms"] ** 2)))
    box_mae = float(np.mean(np.abs(in_box["rsm_err_ms"])))
    box_mape = float(np.mean(np.abs(in_box["rsm_err_ms"]) / in_box["Vp_ms"]) * 100.0)

    return BoundaryCrossCheckResult(
        params=opt.natural_params,
        rsm_predicted_vp=opt.predicted_vp,
        cfd_actual_vp=actual_vp,
        error_ms=float(err),
        error_pct=float(err_pct),
        box_12_df=in_box,
        box_12_rmse=box_rmse,
        box_12_mae=box_mae,
        box_12_mape_pct=box_mape,
    )
