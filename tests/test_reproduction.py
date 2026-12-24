import numpy as np
from savonius_rsm.data import load_design_table, split_blocks
from savonius_rsm.factorial import (
    fit_full_factorial,
    fit_reduced_factorial,
    fit_secondary_responses,
)
from savonius_rsm.rsm import (
    cross_check_boundary,
    fit_quadratic_rsm,
    optimize_rsm_in_bounds,
)
from savonius_rsm.verification import verify_against_paper


def test_all_published_metrics_reproduce():
    df = load_design_table()
    fac, rsm = split_blocks(df)

    fac_full = fit_full_factorial(fac)
    fac_red = fit_reduced_factorial(fac)
    secondary = fit_secondary_responses(fac)
    rsm_res = fit_quadratic_rsm(rsm)
    cc_res = cross_check_boundary(rsm_res, fac)

    ver_df = verify_against_paper(fac_full, fac_red, secondary, rsm_res, cc_res)
    unmatched = ver_df[~ver_df["matched"]]
    assert unmatched.empty, f"Metrics not reproduced:\n{unmatched.to_string(index=False)}"


def test_rsm_coded_and_uncoded_predictions_identical():
    df = load_design_table()
    _, rsm = split_blocks(df)
    rsm_res = fit_quadratic_rsm(rsm)
    assert np.allclose(
        rsm_res.coded_model.fittedvalues.to_numpy(),
        rsm_res.uncoded_model.fittedvalues.to_numpy(),
        atol=1e-9,
    )
    assert rsm_res.pure_error_df == 0


def test_rsm_bounded_optimum_hits_boundary_crosscheck():
    df = load_design_table()
    _, rsm = split_blocks(df)
    rsm_res = fit_quadratic_rsm(rsm)
    opt = optimize_rsm_in_bounds(rsm_res)
    assert np.isclose(opt.natural_params["N"], 9.0, atol=1e-4)
    assert np.isclose(opt.natural_params["L_over_r"], 2.0, atol=1e-4)
    assert np.isclose(opt.natural_params["theta_deg"], 30.0, atol=1e-4)
    assert np.isclose(opt.predicted_vp, 5.5201, atol=1e-3)
