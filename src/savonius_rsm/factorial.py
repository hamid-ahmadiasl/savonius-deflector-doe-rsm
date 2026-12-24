"""Full-factorial ANOVA, reduced factorial model, and secondary responses."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf


@dataclass
class FactorialModelResult:
    response: str
    model: object
    anova_table: pd.DataFrame
    model_f: float
    model_p: float
    r2: float
    r2_adj: float
    r2_pred: float
    se_regression: float


def _compute_press_r2(fitted_model: object, y: np.ndarray) -> float:
    infl = fitted_model.get_influence()
    press = float(np.sum(infl.resid_press ** 2))
    sst = float(np.sum((y - np.mean(y)) ** 2))
    return 1.0 - press / sst


def fit_full_factorial(
    fac_df: pd.DataFrame,
    response: str = "Vp_ms",
) -> FactorialModelResult:
    """Fit the 16-run full-factorial model with all main effects and two-factor interactions."""
    formula = (
        f"{response} ~ C(N) + C(L_over_r) + C(theta_deg) "
        "+ C(N):C(L_over_r) + C(N):C(theta_deg) + C(L_over_r):C(theta_deg)"
    )
    model = smf.ols(formula, data=fac_df).fit()
    anova = sm.stats.anova_lm(model, typ=2)
    r2_pred = _compute_press_r2(model, fac_df[response].to_numpy())
    return FactorialModelResult(
        response=response,
        model=model,
        anova_table=anova,
        model_f=float(model.fvalue),
        model_p=float(model.f_pvalue),
        r2=float(model.rsquared),
        r2_adj=float(model.rsquared_adj),
        r2_pred=float(r2_pred),
        se_regression=float(np.sqrt(model.mse_resid)),
    )


def fit_reduced_factorial(fac_df: pd.DataFrame) -> FactorialModelResult:
    """Fit the reduced factorial model retaining N, L/r, theta, and L/r x theta.

    Reference configuration: N = 5, L/r = 1, theta = 30 deg.
    """
    formula = "Vp_ms ~ C(N) + C(L_over_r) * C(theta_deg)"
    model = smf.ols(formula, data=fac_df).fit()
    anova = sm.stats.anova_lm(model, typ=2)
    r2_pred = _compute_press_r2(model, fac_df["Vp_ms"].to_numpy())
    return FactorialModelResult(
        response="Vp_ms",
        model=model,
        anova_table=anova,
        model_f=float(model.fvalue),
        model_p=float(model.f_pvalue),
        r2=float(model.rsquared),
        r2_adj=float(model.rsquared_adj),
        r2_pred=float(r2_pred),
        se_regression=float(np.sqrt(model.mse_resid)),
    )


def fit_secondary_responses(fac_df: pd.DataFrame) -> dict[str, FactorialModelResult]:
    """Fit full-factorial models for secondary responses Vn and delta_V."""
    return {
        "Vn_ms": fit_full_factorial(fac_df, response="Vn_ms"),
        "delta_V_ms": fit_full_factorial(fac_df, response="delta_V_ms"),
    }


def compute_main_and_interaction_means(fac_df: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Compute main-effect means and the L/r x theta interaction table for Vp."""
    return {
        "by_N": fac_df.groupby("N", as_index=False)["Vp_ms"].mean(),
        "by_L_over_r": fac_df.groupby("L_over_r", as_index=False)["Vp_ms"].mean(),
        "by_theta_deg": fac_df.groupby("theta_deg", as_index=False)["Vp_ms"].mean(),
        "L_x_theta": fac_df.groupby(["theta_deg", "L_over_r"], as_index=False)["Vp_ms"].mean(),
    }
