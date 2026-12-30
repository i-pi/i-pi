"""Tests of the fit of the economised (Eco) open-path spring frequencies."""

# This file is part of i-PI.
# See the "licenses" directory for full license information.

import numpy as np
import pytest

from ipi.utils import eco
from ipi.utils.nmtransform import o_nm_eva
from ipi.utils.units import unit_to_internal
from tools.py.get_np_rad import get_np


def harmonic_grid(nbeads, xmax):
    """Frequency grid, exact targets and endpoint weights of the modes."""
    x = np.linspace(0.01, xmax, 200)
    k = np.arange(1, nbeads)
    weights = 8 * np.cos(k * np.pi / (2 * nbeads)) ** 2 * (k % 2)
    return (x, *eco._targets(x), weights)


@pytest.mark.parametrize("nbeads", [2, 5, 8])
def test_gap_jacobian(nbeads):
    """Checks the analytic Jacobian against central differences."""
    x, fr, fs, weights = harmonic_grid(nbeads, 12.0)
    fc = eco.eco_o_kernel(nbeads, 12.0)
    u = np.random.RandomState(1).normal(size=nbeads - 1)
    y, gaps = eco.map_gaps(u)
    jac = eco._jacobian(y, gaps, x, fr, fs, weights)
    for i in range(nbeads - 1):
        du = np.zeros(nbeads - 1)
        du[i] = 1e-6
        rp = eco._residual(eco.map_gaps(u + du)[0], x, fr, fs, fc, weights)[0]
        rm = eco._residual(eco.map_gaps(u - du)[0], x, fr, fs, fc, weights)[0]
        np.testing.assert_allclose(jac[:, i], (rp - rm) / 2e-6, rtol=1e-5, atol=1e-8)


@pytest.mark.parametrize("nbeads, xmax", [(2, 5.0), (8, 12.0), (16, 21.24)])
def test_open_spectrum(nbeads, xmax):
    """The centroid frequency is zero, the others are positive and ascending
    within each parity, and the fit improves on the Trotter frequencies."""
    eva = eco.eco_o_eva(nbeads, xmax)
    assert eva[0] == 0 and np.all(eva[1:] > 0)
    for parity in (1, 2):
        assert np.all(np.diff(eva[parity::2]) >= 0)

    x, fr, fs, weights = harmonic_grid(nbeads, xmax)
    fc = eco.eco_o_kernel(nbeads, xmax)

    def objective(frequencies):
        return eco._residual(frequencies[1:] * nbeads, x, fr, fs, fc, weights)[1]

    assert objective(eva) < objective(o_nm_eva(nbeads))


def test_endpoint_kernel():
    """With the economised kernel, the end-to-end variance of a harmonic
    oscillator is more accurate than with Trotter springs and kernel."""
    nbeads, xmax = 16, 21.24
    x, _, fs, weights = harmonic_grid(nbeads, xmax)

    def rms_error(eva, kernel):
        s2 = (1 / (x[:, None] ** 2 + (eva[1:] * nbeads) ** 2)) @ weights + kernel
        return np.sqrt(np.mean((s2 / fs - 1) ** 2))

    kernel = eco.eco_o_kernel(nbeads, xmax)
    assert kernel < 1 / nbeads
    assert rms_error(eco.eco_o_eva(nbeads, xmax), kernel) < 0.5 * rms_error(
        o_nm_eva(nbeads), 1 / nbeads
    )


def test_open_inputs():
    """Checks the classical limit and the rejection of invalid cutoffs."""
    np.testing.assert_array_equal(eco.eco_o_eva(1, 10.0), np.zeros(1))
    with pytest.raises(ValueError):
        eco.eco_o_eva(8, -1.0)


@pytest.mark.parametrize("der", [False, True])
def test_radial_moments(tmp_path, monkeypatch, der):
    """Both estimators should recover the finite-P harmonic second moments."""
    monkeypatch.chdir(tmp_path)
    t = unit_to_internal("temperature", "kelvin", 100)
    m = unit_to_internal("mass", "dalton", 1.008)
    w = unit_to_internal("frequency", "inversecm", 6000)
    # For two beads, the separation is sqrt(2) times the only internal mode.
    w1 = 2 * t * eco.eco_o_eva(2, w / t)[1]
    var = 4 * t / (m * (w**2 + w1**2))
    d = np.random.default_rng(42).normal(size=(256, 3)) * np.sqrt(var)
    q = np.hstack((-d / 2, d / 2))
    np.savetxt("q", q)
    np.savetxt("f", -m * w**2 * q)
    get_np("q", "f", "out", len(q), 2, 1.008, 100, 0, 0, 0, der, wmax=6000)

    var += 2 * np.tanh(w / (4 * t)) / (m * w)
    r, h, _ = np.loadtxt("out_4pi_r2_h.data").T
    p, n, _ = np.loadtxt("out_4pi_p2_np.data").T
    np.testing.assert_allclose(r**2 @ h * r[1], 3 * var, rtol=0.01)
    np.testing.assert_allclose(p**2 @ n * p[1], 3 / var, rtol=0.002)
