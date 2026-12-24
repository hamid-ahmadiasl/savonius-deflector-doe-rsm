from pathlib import Path
from savonius_rsm.data import load_design_table, split_blocks
from savonius_rsm.plotting import plot_factorial_effects, plot_rsm_diagnostics, plot_rsm_surfaces
from savonius_rsm.rsm import fit_quadratic_rsm


def test_plots(tmp_path: Path):
    df = load_design_table()
    fac, rsm = split_blocks(df)
    rsm_res = fit_quadratic_rsm(rsm)
    for p in (
        plot_factorial_effects(fac, tmp_path / "f1.png"),
        plot_rsm_surfaces(rsm_res, rsm, tmp_path / "f2.png"),
        plot_rsm_diagnostics(rsm_res, rsm, tmp_path / "f3.png"),
    ):
        assert p.exists() and p.stat().st_size > 10_000
