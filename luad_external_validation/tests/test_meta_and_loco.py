"""
Author: Alexander Rahman
Purpose: Check the beta-binomial recurrence fits, matched ranking, and cohort omissions.
"""

import importlib.util
from pathlib import Path

import numpy as np
from scipy.optimize import check_grad
from scipy.stats import betabinom


def load_meta():
    path = Path(__file__).resolve().parents[1] / "stage_02_tcell_signaling/30_meta_and_loco.py"
    spec = importlib.util.spec_from_file_location("meta_and_loco", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_stable_likelihood_matches_scipy_up_to_count_constants():
    module = load_meta()
    hits = np.array([0, 3, 5, 15])
    totals = np.array([3, 4, 5, 17])
    objective, _ = module.count_likelihood(hits, totals)
    points = [np.array([0.8, 0.24]), np.array([0.42, 0.67])]
    differences = []
    for p, rho in points:
        concentration = 1 / rho - 1
        log_mass = betabinom.logpmf(hits, totals, p * concentration, (1 - p) * concentration).sum()
        differences.append(objective((p, rho))[0] + log_mass)
    np.testing.assert_allclose(differences[0], differences[1], atol=1e-12)
    assert check_grad(lambda x: objective(x)[0], lambda x: objective(x)[1], points[0]) < 1e-5


def test_unanimous_outcomes_are_retained_at_the_boundary():
    module = load_meta()
    counts = ((3, 3), (5, 5), (17, 17))
    result = module.fit_beta_binomial(counts, 3, True)
    assert result["fit_status"] == "all_success"
    assert result["pooled_recurrence"] == result["ci_high"] == 1
    assert result["ci_low"] < 1 and np.isnan(result["rho"])
    assert module.fit_beta_binomial(counts[:2], 3, True)["fit_status"] == "insufficient_cohorts"
