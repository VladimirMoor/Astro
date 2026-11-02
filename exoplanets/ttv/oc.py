"""Linear ephemeris and O-C."""

import numpy as np


def fit_linear_ephemeris(epoch, tc, tc_err):
    """Weighted least-squares fit tc = t0 + P * epoch. Returns t0, P, and their 1-sigma errors."""
    A = np.stack([np.ones_like(epoch, dtype=float), epoch.astype(float)], axis=1)
    w = 1.0 / tc_err**2
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    t0, period = cov @ (A.T @ (w * tc))
    return t0, period, np.sqrt(cov[0, 0]), np.sqrt(cov[1, 1])


def o_minus_c(epoch, tc, t0, period):
    return tc - (t0 + period * epoch)
