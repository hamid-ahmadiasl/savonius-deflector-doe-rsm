"""Companion package for Ahmadi Asl et al. (Wind Engineering, 2026)."""

from .data import load_design_table, split_blocks, to_coded, from_coded
from .factorial import (
    fit_full_factorial,
    fit_reduced_factorial,
    fit_secondary_responses,
    compute_main_and_interaction_means,
)
from .rsm import (
    fit_quadratic_rsm,
    optimize_rsm_in_bounds,
    cross_check_boundary,
)
from .verification import verify_against_paper

__all__ = [
    "load_design_table",
    "split_blocks",
    "to_coded",
    "from_coded",
    "fit_full_factorial",
    "fit_reduced_factorial",
    "fit_secondary_responses",
    "compute_main_and_interaction_means",
    "fit_quadratic_rsm",
    "optimize_rsm_in_bounds",
    "cross_check_boundary",
    "verify_against_paper",
]
