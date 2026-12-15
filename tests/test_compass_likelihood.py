"""The COMPASS SNV likelihood (--run-compass-likelihood) against COMPASS's model.

COMPASS (Scores::compute_SNV_loglikelihoods, commit 8238988): for a genotype
with c_ref reference and c_alt alternative copies, sum over every way k of the
reference and l of the alternative copies survive allelic dropout (not both 0):
P(k, l) x BetaBinom(v | r + v, omega f, omega (1 - f)), with
f = l/(k+l) (1 - e) + k/(k+l) e, omega = omega_hom if k == 0 or l == 0 else
omega_het, and P(k, l) binomial in the dropout rates, conditioned on not
losing every copy. The read-count binomial coefficient is left out.
"""
import itertools
import os
import sys

import numpy as np
import pytest
from scipy.special import comb, logsumexp
from scipy.stats import betabinom

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'src'))
from solveLongitudinallyObservedPerfectPhylogeny import solveLongitudinallyObservedPerfectPhylogeny as Solver  # noqa: E402


def compass_model(c_ref, c_alt, r, v, d_ref, d_alt, e, omega_hom=50.0, omega_het=8.0):
    if c_ref == 0:
        c_alt = 1
    terms = []
    for k, l in itertools.product(range(c_ref + 1), range(c_alt + 1)):
        if k == 0 and l == 0:
            continue
        p_config = (comb(c_ref, k) * (1 - d_ref) ** k * d_ref ** (c_ref - k)
                    * comb(c_alt, l) * (1 - d_alt) ** l * d_alt ** (c_alt - l)
                    / (1 - d_ref ** c_ref * d_alt ** c_alt))
        omega = omega_hom if (k == 0 or l == 0) else omega_het
        f = l / (k + l) * (1 - e) + k / (k + l) * e
        reads = betabinom.logpmf(v, r + v, omega * f, omega * (1 - f)) - np.log(comb(r + v, v))
        terms.append(np.log(p_config) + reads)
    return logsumexp(terms)


@pytest.mark.parametrize('c_ref, c_alt', [(1, 1), (2, 0), (1, 0), (0, 2), (2, 1), (1, 2), (3, 1)])
@pytest.mark.parametrize('r, v', [(30, 0), (22, 8), (15, 15), (2, 28), (0, 0)])
@pytest.mark.parametrize('dropout, e', [(0.01, 0.02), (0.05, 0.001), (0.2, 0.02)])
def test_matches_compass_model(c_ref, c_alt, r, v, dropout, e):
    produced = Solver.compute_SNV_loglikelihoods(c_ref, c_alt, r, v, 0, dropout, dropout, 1, e)[0][0]
    assert produced == pytest.approx(compass_model(c_ref, c_alt, r, v, dropout, dropout, e), abs=1e-9)


def test_dropout_expectations():
    # Heterozygous cell with only variant reads: the reference copy almost surely dropped out.
    _, ref_dropouts, alt_dropouts = Solver.compute_SNV_loglikelihoods(1, 1, 0, 30, 0, 0.05, 0.05, 2)
    assert len(ref_dropouts) == 2
    assert ref_dropouts[0] > 0.95 and alt_dropouts[0] < 0.01   # overdispersed het (omega 8) keeps ~2%


def test_presence_coefficient_sign():
    # The coefficient Phyllochron uses: heterozygous minus homozygous reference.
    def coeff(r, v, e=0.02):
        ll = Solver.compute_SNV_loglikelihoods
        return ll(1, 1, r, v, 0, 0.01, 0.01, 1, e)[0][0] - ll(2, 0, r, v, 0, 0.01, 0.01, 1, e)[0][0]
    assert coeff(30, 0) < 0
    assert coeff(22, 8) > 0          # the old code (no dropout-free configuration) gave -15.6
    assert coeff(15, 15) > coeff(22, 8)
