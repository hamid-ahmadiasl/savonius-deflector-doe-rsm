"""Data loading, validation, and coded-variable transforms."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pandas as pd

REQUIRED_COLUMNS = [
    "design_block",
    "paper_table",
    "paper_run",
    "N",
    "L_over_r",
    "theta_deg",
    "v_pos_center_ms",
    "v_pos_edge_ms",
    "v_neg_center_ms",
    "v_neg_edge_ms",
    "Vp_ms",
    "Vn_ms",
    "delta_V_ms",
]

# RSM coding parameters from Ahmadi Asl et al. (2026), Section "Response-surface refinement"
CODING_CENTER = {"N": 7.0, "L_over_r": 1.5, "theta_deg": 37.5}
CODING_HALF_RANGE = {"N": 2.0, "L_over_r": 0.5, "theta_deg": 7.5}


def default_data_path() -> Path:
    """Return the default path to data/design_table.csv relative to the repository root."""
    return Path(__file__).resolve().parents[2] / "data" / "design_table.csv"


def to_coded(df: pd.DataFrame) -> pd.DataFrame:
    """Add coded RSM variables x1 (N), x2 (L/r), x3 (theta_deg) to a copy of df."""
    out = df.copy()
    out["x1"] = (out["N"] - CODING_CENTER["N"]) / CODING_HALF_RANGE["N"]
    out["x2"] = (out["L_over_r"] - CODING_CENTER["L_over_r"]) / CODING_HALF_RANGE["L_over_r"]
    out["x3"] = (out["theta_deg"] - CODING_CENTER["theta_deg"]) / CODING_HALF_RANGE["theta_deg"]
    return out


def from_coded(x1: float, x2: float, x3: float) -> dict[str, float]:
    """Convert coded RSM variables (x1, x2, x3) back to natural factor units."""
    return {
        "N": CODING_CENTER["N"] + CODING_HALF_RANGE["N"] * float(x1),
        "L_over_r": CODING_CENTER["L_over_r"] + CODING_HALF_RANGE["L_over_r"] * float(x2),
        "theta_deg": CODING_CENTER["theta_deg"] + CODING_HALF_RANGE["theta_deg"] * float(x3),
    }


def load_design_table(path: str | Path | None = None) -> pd.DataFrame:
    """Load and validate the 33-run CFD design table."""
    csv_path = Path(path) if path is not None else default_data_path()
    df = pd.read_csv(csv_path)

    missing = [c for c in REQUIRED_COLUMNS if c not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns in {csv_path}: {missing}")

    # Verify response identities
    vp_calc = 0.5 * (df["v_pos_center_ms"] + df["v_pos_edge_ms"])
    vn_calc = 0.5 * (df["v_neg_center_ms"] + df["v_neg_edge_ms"])
    dv_calc = df["Vp_ms"] - df["Vn_ms"]
    if not np.allclose(df["Vp_ms"], vp_calc, atol=1e-4):
        raise ValueError("Vp_ms does not match (v_pos_center_ms + v_pos_edge_ms) / 2")
    if not np.allclose(df["Vn_ms"], vn_calc, atol=1e-4):
        raise ValueError("Vn_ms does not match (v_neg_center_ms + v_neg_edge_ms) / 2")
    if not np.allclose(df["delta_V_ms"], dv_calc, atol=1e-4):
        raise ValueError("delta_V_ms does not match Vp_ms - Vn_ms")

    return to_coded(df)


def split_blocks(df: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Split the design table into (factorial_16, rsm_supplementary_17)."""
    fac = df[df["design_block"] == "factorial"].reset_index(drop=True)
    rsm = df[df["design_block"] == "rsm_supplementary"].reset_index(drop=True)
    return fac, rsm
