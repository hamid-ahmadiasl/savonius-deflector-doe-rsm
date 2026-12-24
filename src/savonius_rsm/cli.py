"""Command-line entrypoint to reproduce the paper's DOE/RSM analysis."""

from __future__ import annotations

import argparse
from pathlib import Path

from .data import load_design_table, split_blocks
from .factorial import fit_full_factorial, fit_reduced_factorial, fit_secondary_responses
from .plotting import (
    plot_factorial_effects,
    plot_rsm_diagnostics,
    plot_rsm_surfaces,
)
from .rsm import cross_check_boundary, fit_quadratic_rsm
from .verification import verify_against_paper


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Reproduce Ahmadi Asl et al. (2026) DOE/RSM analysis.")
    parser.add_argument("--data", type=Path, default=None, help="Path to design_table.csv")
    parser.add_argument(
        "--figures-dir",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "reports" / "figures",
        help="Output directory for generated PNG figures",
    )
    parser.add_argument("--no-figures", action="store_true", help="Skip figure generation")
    args = parser.parse_args(argv)

    df = load_design_table(args.data)
    fac_df, rsm_df = split_blocks(df)

    fac_full = fit_full_factorial(fac_df)
    fac_red = fit_reduced_factorial(fac_df)
    secondary = fit_secondary_responses(fac_df)
    rsm_res = fit_quadratic_rsm(rsm_df)
    cc_res = cross_check_boundary(rsm_res, fac_df)

    ver_df = verify_against_paper(fac_full, fac_red, secondary, rsm_res, cc_res)
    n_matched = int(ver_df["matched"].sum())
    n_total = len(ver_df)

    print("=== Paper Reproduction Verification ===")
    print(f"Matched {n_matched}/{n_total} published metrics within tolerance.")
    if n_matched < n_total:
        print(ver_df[~ver_df["matched"]].to_string(index=False))

    print("\n=== Boundary Cross-Check (N=9, L/r=2, theta=30 deg) ===")
    print(
        f"RSM predicted = {cc_res.rsm_predicted_vp:.4f} m/s | "
        f"CFD actual = {cc_res.cfd_actual_vp:.4f} m/s | "
        f"Difference = {cc_res.error_ms:+.4f} m/s ({cc_res.error_pct:+.2f}%)"
    )

    if not args.no_figures:
        plot_factorial_effects(fac_df, args.figures_dir / "01_factorial_main_effects_interaction.png")
        plot_rsm_surfaces(rsm_res, rsm_df, args.figures_dir / "02_rsm_response_surfaces.png")
        plot_rsm_diagnostics(rsm_res, rsm_df, args.figures_dir / "03_rsm_diagnostics.png")
        print(f"\nSaved 3 figures to {args.figures_dir}")

    return 0 if n_matched == n_total else 1


if __name__ == "__main__":
    raise SystemExit(main())
