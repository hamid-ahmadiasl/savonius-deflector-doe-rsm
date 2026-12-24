import numpy as np
from savonius_rsm.data import load_design_table, split_blocks


def test_design_table_shape_and_blocks():
    df = load_design_table()
    assert len(df) == 33
    fac, rsm = split_blocks(df)
    assert len(fac) == 16
    assert len(rsm) == 17
    assert set(fac["N"].unique()) == {5, 8, 9, 12}
    assert set(rsm["N"].unique()) == {5, 7, 9}


def test_highest_and_lowest_direct_cfd_runs():
    df = load_design_table()
    fac, _ = split_blocks(df)
    # Paper: highest directly simulated Vp = 5.015 m/s at (N=5, L/r=2, theta=45)
    best = df.loc[df["Vp_ms"].idxmax()]
    assert int(best["N"]) == 5
    assert np.isclose(best["L_over_r"], 2.0)
    assert np.isclose(best["theta_deg"], 45.0)
    assert np.isclose(best["Vp_ms"], 5.015)

    # Paper: lowest factorial Vp = 3.580 m/s at (N=8, L/r=1, theta=30)
    worst_fac = fac.loc[fac["Vp_ms"].idxmin()]
    assert int(worst_fac["N"]) == 8
    assert np.isclose(worst_fac["L_over_r"], 1.0)
    assert np.isclose(worst_fac["theta_deg"], 30.0)
    assert np.isclose(worst_fac["Vp_ms"], 3.580)
