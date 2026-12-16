"""Asymptotic one-sided profile-likelihood conventions for indirect limits."""
from statistics import NormalDist

STANDARD_NORMAL = NormalDist()
# Square of the one-sided 95% normal quantile.
UPPER_LIMIT_Q95 = 2.705543454095404


def upper_limit_threshold(confidence):
    if not 0.5 < confidence < 1.0:
        raise ValueError('One-sided confidence must be between 0.5 and 1')
    if confidence == .95:
        return UPPER_LIMIT_Q95
    return STANDARD_NORMAL.inv_cdf(confidence)**2
