"""Publication-quality figures for the factorial DOE and RSM analysis."""

from __future__ import annotations

from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from .factorial import compute_main_and_interaction_means
from .rsm import RSMResult, predict_rsm_coded

plt.rcParams.update(
    {
        "font.size": 10,
        "axes.titlesize": 11,
        "axes.labelsize": 10,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "figure.dpi": 150,
    }
)


def plot_factorial_effects(fac_df: pd.DataFrame, out_path: Path) -> Path:
    """2x2 panel: main effects (N, L/r, theta) and L/r x theta interaction."""
    means = compute_main_and_interaction_means(fac_df)
    fig, axes = plt.subplots(2, 2, figsize=(10, 7.5))

    # (a) Deflector number
    ax = axes[0, 0]
    d = means["by_N"]
    ax.plot(d["N"], d["Vp_ms"], marker="o", linewidth=2, color="#1f77b4")
    for _, r in d.iterrows():
        offset = -14 if int(r["N"]) == 8 else 7
        ax.annotate(f"{r['Vp_ms']:.3f}", (r["N"], r["Vp_ms"]), textcoords="offset points", xytext=(0, offset), ha="center", fontsize=9)
    ax.set_title("(a) Main Effect: Deflector Number ($N$)")
    ax.set_xlabel("Deflector number, $N$")
    ax.set_ylabel("Mean $V_p$ (m/s)")
    ax.set_xticks(d["N"])
    ax.set_ylim(3.85, 4.82)

    # (b) Normalized deflector length
    ax = axes[0, 1]
    d = means["by_L_over_r"]
    ax.plot(d["L_over_r"], d["Vp_ms"], marker="s", linewidth=2, color="#2ca02c")
    for _, r in d.iterrows():
        ax.annotate(f"{r['Vp_ms']:.3f}", (r["L_over_r"], r["Vp_ms"]), textcoords="offset points", xytext=(0, 7), ha="center", fontsize=9)
    ax.set_title("(b) Main Effect: Normalized Length ($L/r$)")
    ax.set_xlabel("Normalized deflector length, $L/r$")
    ax.set_ylabel("Mean $V_p$ (m/s)")
    ax.set_xticks([1, 2])
    ax.set_ylim(4.10, 4.65)

    # (c) Deflector angle
    ax = axes[1, 0]
    d = means["by_theta_deg"]
    ax.plot(d["theta_deg"], d["Vp_ms"], marker="^", linewidth=2, color="#d62728")
    for _, r in d.iterrows():
        ax.annotate(f"{r['Vp_ms']:.3f}", (r["theta_deg"], r["Vp_ms"]), textcoords="offset points", xytext=(0, 7), ha="center", fontsize=9)
    ax.set_title(r"(c) Main Effect: Deflector Angle ($\theta$)")
    ax.set_xlabel(r"Deflector angle, $\theta$ (deg)")
    ax.set_ylabel("Mean $V_p$ (m/s)")
    ax.set_xticks([30, 45])
    ax.set_ylim(4.10, 4.65)

    # (d) Length x Angle interaction
    ax = axes[1, 1]
    inter = means["L_x_theta"]
    for th, color, marker in [(30.0, "#1f77b4", "o"), (45.0, "#ff7f0e", "D")]:
        sub = inter[inter["theta_deg"] == th]
        ax.plot(sub["L_over_r"], sub["Vp_ms"], marker=marker, linewidth=2, color=color, label=rf"$\theta = {int(th)}^\circ$")
        for _, r in sub.iterrows():
            dy = -14 if (th == 45.0 and r["L_over_r"] == 1.0) else 7
            ax.annotate(f"{r['Vp_ms']:.3f}", (r["L_over_r"], r["Vp_ms"]), textcoords="offset points", xytext=(0, dy), ha="center", fontsize=9)
    ax.set_title(r"(d) Interaction: $L/r \times \theta$")
    ax.set_xlabel("Normalized deflector length, $L/r$")
    ax.set_ylabel("Mean $V_p$ (m/s)")
    ax.set_xticks([1, 2])
    ax.set_ylim(4.15, 4.88)
    ax.legend(frameon=True)

    fig.suptitle(r"Initial 16-Run Full-Factorial Design: Main Effects and $L/r \times \theta$ Interaction", fontsize=12, fontweight="bold")
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_rsm_surfaces(rsm_res: RSMResult, rsm_df: pd.DataFrame, out_path: Path) -> Path:
    """Three contour slices of the quadratic RSM matching Figure 6 of the paper."""
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
    grid = np.linspace(-1.0, 1.0, 81)
    G1, G2 = np.meshgrid(grid, grid)
    levels = np.linspace(2.8, 5.4, 14)

    # (a) N vs L/r at theta = 37.5 deg (x3 = 0)
    Z1 = predict_rsm_coded(rsm_res, G1, G2, np.zeros_like(G1))
    cs = axes[0].contourf(7 + 2 * G1, 1.5 + 0.5 * G2, Z1, levels=levels, cmap="viridis", extend="both")
    c_lines = axes[0].contour(7 + 2 * G1, 1.5 + 0.5 * G2, Z1, levels=levels[::2], colors="white", linewidths=0.7, alpha=0.8)
    axes[0].clabel(c_lines, inline=True, fontsize=8, fmt="%.2f")
    sub = rsm_df[np.isclose(rsm_df["theta_deg"], 37.5)]
    axes[0].scatter(sub["N"], sub["L_over_r"], c="red", edgecolor="white", s=45, zorder=5, label=r"CFD ($\theta=37.5^\circ$)")
    axes[0].set_title(r"(a) $N$ vs $L/r$ at $\theta = 37.5^\circ$")
    axes[0].set_xlabel("Deflector number, $N$")
    axes[0].set_ylabel("Normalized length, $L/r$")
    axes[0].legend(loc="lower right", fontsize=8)

    # (b) N vs theta at L/r = 1.5 (x2 = 0)
    Z2 = predict_rsm_coded(rsm_res, G1, np.zeros_like(G1), G2)
    axes[1].contourf(7 + 2 * G1, 37.5 + 7.5 * G2, Z2, levels=levels, cmap="viridis", extend="both")
    c_lines = axes[1].contour(7 + 2 * G1, 37.5 + 7.5 * G2, Z2, levels=levels[::2], colors="white", linewidths=0.7, alpha=0.8)
    axes[1].clabel(c_lines, inline=True, fontsize=8, fmt="%.2f")
    sub = rsm_df[np.isclose(rsm_df["L_over_r"], 1.5)]
    axes[1].scatter(sub["N"], sub["theta_deg"], c="red", edgecolor="white", s=45, zorder=5, label="CFD ($L/r=1.5$)")
    axes[1].set_title(r"(b) $N$ vs $\theta$ at $L/r = 1.5$")
    axes[1].set_xlabel("Deflector number, $N$")
    axes[1].set_ylabel(r"Deflector angle, $\theta$ (deg)")
    axes[1].legend(loc="lower right", fontsize=8)

    # (c) L/r vs theta at N = 7 (x1 = 0)
    Z3 = predict_rsm_coded(rsm_res, np.zeros_like(G1), G1, G2)
    axes[2].contourf(1.5 + 0.5 * G1, 37.5 + 7.5 * G2, Z3, levels=levels, cmap="viridis", extend="both")
    c_lines = axes[2].contour(1.5 + 0.5 * G1, 37.5 + 7.5 * G2, Z3, levels=levels[::2], colors="white", linewidths=0.7, alpha=0.8)
    axes[2].clabel(c_lines, inline=True, fontsize=8, fmt="%.2f")
    sub = rsm_df[rsm_df["N"] == 7]
    axes[2].scatter(sub["L_over_r"], sub["theta_deg"], c="red", edgecolor="white", s=45, zorder=5, label="CFD ($N=7$)")
    axes[2].set_title(r"(c) $L/r$ vs $\theta$ at $N = 7$")
    axes[2].set_xlabel("Normalized length, $L/r$")
    axes[2].set_ylabel(r"Deflector angle, $\theta$ (deg)")
    axes[2].legend(loc="lower right", fontsize=8)

    cbar = fig.colorbar(cs, ax=axes, shrink=0.9, pad=0.02)
    cbar.set_label("Predicted $V_p$ (m/s)")
    fig.suptitle("Second-Order Response Surface Contours for Driving-Side Velocity $V_p$", fontsize=12, fontweight="bold")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_rsm_diagnostics(rsm_res: RSMResult, rsm_df: pd.DataFrame, out_path: Path) -> Path:
    """2x2 diagnostic panel: Predicted vs Actual, Residuals vs Fitted, Normal Q-Q, LOO Residuals."""
    y = rsm_df["Vp_ms"].to_numpy()
    fitted = rsm_res.coded_model.fittedvalues.to_numpy()
    resid = rsm_res.coded_model.resid.to_numpy()
    loo_resid = rsm_res.loo_residuals

    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.0))

    # (a) Predicted vs Actual
    ax = axes[0, 0]
    lo, hi = min(y.min(), fitted.min()) - 0.15, max(y.max(), fitted.max()) + 0.15
    ax.plot([lo, hi], [lo, hi], "k--", linewidth=1.2, label="1:1 line")
    ax.scatter(y, fitted, color="#1f77b4", s=55, edgecolor="white", label=rf"In-sample ($R^2={rsm_res.r2*100:.2f}\%$)")
    ax.scatter(y, rsm_res.loo_predictions, color="#ff7f0e", marker="^", s=50, alpha=0.85, label=rf"LOOCV ($R^2_{{pred}}={rsm_res.r2_pred*100:.2f}\%$)")
    ax.set_title("(a) Predicted vs Actual $V_p$ (17 RSM Runs)")
    ax.set_xlabel("CFD $V_p$ (m/s)")
    ax.set_ylabel("Predicted $V_p$ (m/s)")
    ax.legend(fontsize=8.5)

    # (b) Residuals vs Fitted
    ax = axes[0, 1]
    ax.axhline(0, color="black", linestyle="--", linewidth=1.0)
    ax.scatter(fitted, resid, color="#1f77b4", s=55, edgecolor="white")
    ax.set_title("(b) In-Sample Residuals vs Fitted")
    ax.set_xlabel("Fitted $V_p$ (m/s)")
    ax.set_ylabel("Residual (m/s)")

    # (c) Normal Q-Q plot
    ax = axes[1, 0]
    (osm, osr), (slope, intercept, _) = stats.probplot(resid, dist="norm")
    ax.scatter(osm, osr, color="#2ca02c", s=55, edgecolor="white")
    ax.plot(osm, slope * np.array(osm) + intercept, "k--", linewidth=1.2)
    ax.set_title("(c) Normal Q-Q Plot of RSM Residuals")
    ax.set_xlabel("Theoretical Quantiles")
    ax.set_ylabel("Ordered Residuals (m/s)")

    # (d) Per-run In-sample vs LOO residuals
    ax = axes[1, 1]
    runs = rsm_df["paper_run"].to_numpy()
    w = 0.36
    ax.axhline(0, color="black", linewidth=0.9)
    ax.bar(runs - w / 2, resid, width=w, color="#1f77b4", label="In-sample")
    ax.bar(runs + w / 2, loo_resid, width=w, color="#ff7f0e", label="LOOCV (PRESS)")
    ax.set_title("(d) In-Sample vs Leave-One-Out Residuals by Run")
    ax.set_xlabel("Table 4 Run Index")
    ax.set_ylabel("Residual (m/s)")
    ax.set_xticks(runs)
    ax.legend(fontsize=8.5)

    fig.suptitle("Quadratic Response-Surface Diagnostics (17 Supplementary CFD Runs)", fontsize=12, fontweight="bold")
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)
    return out_path

