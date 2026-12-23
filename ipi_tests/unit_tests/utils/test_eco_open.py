"""Numerical checks for the open-path Eco fit."""

import numpy as np
import pytest

from ipi.utils import eco


@pytest.mark.parametrize("numpy_only", [False, True])
def test_open_reference(monkeypatch, numpy_only):
    """Compare both QR routes with the independent Fortran fit at P=16."""
    if numpy_only:
        monkeypatch.setattr(eco, "dgels", None)
    # openlm.f with P=16, xmax=21.24 and a Matsubara start. Modes of
    # different parity can cross. The high modes form two plateaus.
    ref = [0, 0.194286627919, 0.900022607949, 0.491581989680]
    ref += [0.900022741023, 1.546608757639] * 6
    y, report = eco.lmfit(16, 21.24)
    assert report["status"] == 0
    assert report["ngrid"] == 213
    np.testing.assert_allclose(y / 16, ref[1:], atol=1e-6, rtol=0)
    np.testing.assert_allclose(
        [report["rms_gyration"], report["rms_endpoint"]],
        [0.033260111325, 0.028061350736],
        atol=1e-8,
        rtol=0,
    )
    assert eco.eco_o_kernel(16, 21.24) == pytest.approx(0.05469431352)


@pytest.mark.parametrize("p", [2, 7, 8])
def test_gap_jacobian(p):
    """Check the chain rule for both parities against central differences."""
    x = np.array([1e-6, 0.5, 3.2, 6.3])
    fr, fs = eco._targets(x)
    np.testing.assert_allclose([fr[0], fs[0]], [1 / 6, 1], atol=1e-12, rtol=0)
    fc = eco.eco_o_kernel(p, 7)
    k = np.arange(1, p)
    weights = 8 * np.cos(k * np.pi / (2 * p)) ** 2 * (k % 2)
    u = np.linspace(-0.6, 1.4, p - 1)
    y, gaps = eco.map_gaps(u)
    np.testing.assert_allclose(gaps, np.exp(u))
    np.testing.assert_allclose(y[:2], gaps[:2])
    np.testing.assert_allclose(y[2:] - y[:-2], gaps[2:])

    def residual(v):
        return eco._residual(eco.map_gaps(v)[0], x, fr, fs, fc, weights)[0]

    jac = eco._jacobian(y, gaps, x, fr, fs, weights)
    for i, delta in enumerate(1e-5 * np.eye(len(u))):
        fd = (residual(u + delta) - residual(u - delta)) / 2e-5
        np.testing.assert_allclose(jac[:, i], fd, rtol=2e-6, atol=1e-9)


@pytest.mark.parametrize("p, xmax", [(2, 1e-7), (3, 1.5), (8, 32), (9, 66.405)])
def test_open_spectrum(p, xmax):
    """Check the centroid and ordering within parity, allowing rounded ties."""
    eva = eco.eco_o_eva(p, xmax)
    assert eva.shape == (p,)
    assert eva[0] == 0
    assert np.isfinite(eva).all() and np.all(eva[1:] > 0)
    assert np.all(eva[3:] >= eva[1:-2])


def test_open_inputs():
    """Check the classical limit, the quadrature bound and initial gaps."""
    np.testing.assert_array_equal(eco.eco_o_eva(1, 21.24), [0.0])
    for invalid in [0, -1, np.inf, np.nan]:
        with pytest.raises(ValueError):
            eco.eco_o_eva(4, invalid)
    with pytest.raises(ValueError, match="midpoint"):
        eco.lmfit(4, 1001)
    with pytest.raises(ValueError, match="midpoint"):
        eco.lmfit(4, 10, ngrid=2.5)
    with pytest.raises(ValueError, match="bead count"):
        eco.lmfit(2.5, 10)
    with pytest.raises(ValueError, match="gaps"):
        eco.lmfit(4, 10, y0=[1, 2, 1])
    with pytest.raises(ValueError, match="starting frequencies"):
        eco.lmfit(4, 10, y0=[1, 2])
    # A supplied start can cross between parities.
    _, report = eco.lmfit(4, 10, y0=[1, 4, 3], maxiter=1)
    assert report["status"] == 2


def test_qr_step(monkeypatch):
    """The damped step minimises the augmented least-squares residual."""
    j = np.array([[2.0, 4.0], [1.0, 2.0], [-1.0, -2.0]])
    r = np.array([1.0, 0.0, -2.0])
    scale = np.linalg.norm(j, axis=0)
    a = np.vstack((j, 0.1 * np.diag(scale)))
    expected = np.linalg.lstsq(a, np.r_[-r, 0.0, 0.0], rcond=None)[0]
    np.testing.assert_allclose(eco._lm_step(j, r, scale, 0.01), expected)
    monkeypatch.setattr(eco, "dgels", None)
    np.testing.assert_allclose(eco._lm_step(j, r, scale, 0.01), expected)


def test_failed_fit(monkeypatch):
    """Never pass an unconverged spectrum to the engine."""
    monkeypatch.setattr(eco, "lmfit", lambda *a, **kw: (None, {"status": 1}))
    with pytest.raises(RuntimeError, match="Open-path Eco fit failed"):
        eco.eco_o_eva(4, 10)
