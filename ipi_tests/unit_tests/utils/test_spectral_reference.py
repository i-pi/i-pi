"""Spectral-analysis checks against oscillator and discrete-correlation identities."""

import numpy as np
import pytest
from ipi.utils.tools.gle import (
    Aqp,
    Dqp,
    Cqp,
    gle_frequency_kernel,
    isra_deconvolute,
    gle_convolute_spectrum,
    gle_deconvolute_spectrum,
)
from ipi.utils.tools.acf_xyz import compute_acf_xyz, AutocorrelationAccumulator


@pytest.mark.parametrize("frequency", [1.0, 0.2, 3.0])
@pytest.mark.parametrize("auxiliary", [False, True])
def test_gle_covariance_solves_lyapunov_equation(frequency, auxiliary):
    ap = np.array([[1.0, 0.3], [-0.3, 2.0]]) if auxiliary else np.array([[0.7]])
    dp = ap + ap.T
    a = Aqp(frequency, ap)
    d = Dqp(frequency, dp)
    c = Cqp(frequency, a, d)
    np.testing.assert_allclose(a @ c + c @ a.T, d, atol=1e-12)
    np.testing.assert_allclose(
        c, np.diag([1 / frequency**2] + [1.0] * len(ap)), atol=1e-12
    )


def test_langevin_spectrum_matches_damped_oscillator_response():
    omega = np.linspace(0.05, 5, 100)
    # Kept off the grid's critical damping, omega = gamma/2, where the
    # oscillator's drift matrix cannot be diagonalized.
    gamma = 0.61
    dw = omega[1] - omega[0]
    kernel = gle_frequency_kernel(omega, np.array([[gamma]]), np.array([[2 * gamma]]))
    # the kernel is the average of the spectrum over each bin of the grid
    sub = (np.arange(200) + 0.5) / 200 - 0.5
    w = (omega[:, None] + sub * dw)[:, None, :]
    w0 = omega[None, :, None]
    expected = 2 / np.pi * dw * gamma * w**2 / ((w0**2 - w**2) ** 2 + gamma**2 * w**2)
    np.testing.assert_allclose(kernel, expected.mean(axis=2), rtol=1e-5, atol=1e-12)


# a GLE with a friction that goes from 2 at zero frequency to 150 at high frequency
NARROW_AP = np.array([[150.0, 149.0], [149.0, 150.0]])


@pytest.mark.parametrize(
    "ap",
    [
        NARROW_AP,
        np.array([[531.0]]),
        np.array([[50.0]]),
        np.array([[0.01]]),
        np.array([[0.0, 30.0], [-30.0, 200.0]]),
        np.array([[0.0, 3.0], [-3.0, 200.0]]),
    ],
)
def test_frequency_kernel_conserves_weight(ap):
    """The spectrum of each oscillator integrates to one, minus the tail beyond
    the grid, also when its line is narrower than the grid spacing."""
    omega = np.arange(0, 4600, 8.0)
    kernel = gle_frequency_kernel(omega, ap, ap + ap.T)
    weights = np.ones(len(omega))
    weights[0] = 0.5
    tail = 2 / np.pi * ap[0, 0] / (omega[-1] + 4.0)
    assert np.all(kernel >= 0)
    np.testing.assert_allclose(
        (weights @ kernel)[1:100], 1 - tail, atol=0.02 * tail + 1e-5
    )


@pytest.mark.parametrize("friction", [1e3, 1e5, 1e6])
def test_frequency_kernel_overdamped(friction):
    """The kernel is that of a damped oscillator also when the friction is
    much larger than its frequency."""
    omega = np.arange(200) * 1.0
    ap = np.array([[friction]])
    kernel = gle_frequency_kernel(omega, ap, 2 * ap)
    assert np.isfinite(kernel).all() and np.all(kernel >= 0)
    # average over each bin of the spectrum of the oscillator of frequency w0
    fine = (omega[1:, None] + (np.arange(200) + 0.5) / 200 - 0.5)[:, :, None]
    w0 = omega[None, None, 1:]
    spectrum = friction * fine**2 / ((w0**2 - fine**2) ** 2 + (friction * fine) ** 2)
    np.testing.assert_allclose(
        kernel[1:, 1:], 2 / np.pi * spectrum.mean(axis=1), rtol=1e-5
    )


def test_spectrum_functions_arguments():
    """The frequencies can be a list or integers, and a few steps of
    deconvolution need no stride."""
    omega = list(range(50))
    ap = [[2.0]]
    spectrum = np.exp(-0.5 * ((np.arange(50) - 20) / 3.0) ** 2)
    convoluted = gle_convolute_spectrum(omega, spectrum, ap)
    np.testing.assert_allclose(
        convoluted, gle_convolute_spectrum(np.arange(50.0), spectrum, ap)
    )
    result = gle_deconvolute_spectrum(omega, convoluted, ap, steps=3)
    assert np.isfinite(result).all()
    np.testing.assert_allclose(
        gle_deconvolute_spectrum(omega, convoluted, ap, steps=0), convoluted
    )


def test_frequency_kernel_narrow_line_matches_bin_average():
    """A line narrower than the grid spacing: the kernel is the average over
    the bins of the spectrum, here evaluated on a fine grid."""
    omega = np.arange(0, 4600, 8.0)
    omega_0 = omega[6]
    kernel = gle_frequency_kernel(omega, NARROW_AP, NARROW_AP + NARROW_AP.T)

    a = Aqp(omega_0, NARROW_AP)
    c = np.diag([1 / omega_0**2, 1.0, 1.0])
    fine = (np.arange(16000) + 0.5) * 0.01 + 4.0
    spectrum = [(a @ np.linalg.inv(a @ a + w**2 * np.eye(3)) @ c)[1, 1] for w in fine]
    expected = np.reshape(spectrum, (20, 800)).mean(axis=1) * 8.0 * 2 / np.pi
    np.testing.assert_allclose(kernel[1:21, 6], expected, rtol=1e-4)


def test_deconvolution_recovers_convolved_spectrum():
    omega = np.arange(0, 4600, 8.0)
    kernel = gle_frequency_kernel(omega, NARROW_AP, NARROW_AP + NARROW_AP.T)
    spectrum = sum(
        h * np.exp(-0.5 * ((omega - w0) / s) ** 2)
        for h, w0, s in [(1.0, 600, 120), (0.5, 1650, 60), (0.8, 3500, 100)]
    )
    result, spectra, errors, curvature = isra_deconvolute(
        omega, kernel @ spectrum, kernel, steps=400, stride=40
    )
    assert np.all(np.diff(errors) < 0)
    np.testing.assert_allclose(result, spectrum, atol=0.05)


def test_deconvolution_recovers_identity_spectrum():
    omega = np.arange(20.0)
    y = np.exp(-(((omega - 10) / 3) ** 2)) + 0.01
    result, spectra, errors, curvature = isra_deconvolute(
        omega, y, np.eye(20), steps=20, stride=2
    )
    np.testing.assert_allclose(result, y, atol=1e-14)
    np.testing.assert_allclose(spectra, np.tile(y, (9, 1)), atol=1e-14)
    np.testing.assert_allclose(errors, 0, atol=1e-25)
    assert np.all(curvature >= 0)


@pytest.mark.parametrize(
    "window",
    [
        "none",
        "cosine-hanning",
        "cosine-hamming",
        "cosine-blackman",
        "triangle-bartlett",
    ],
)
@pytest.mark.parametrize("derivative", [False, True])
def test_xyz_correlation_matches_direct_sum(tmp_path, window, derivative):
    data = np.column_stack(
        [
            np.sin(np.arange(16) * 2 * np.pi / 16),
            np.cos(np.arange(16) * 4 * np.pi / 16),
            np.zeros(16),
        ]
    )
    path = tmp_path / "series.xyz"
    with path.open("w") as f:
        for xyz in data:
            f.write("2\nframe\nH " + " ".join(map(str, xyz)) + "\nO 9 9 9\n")
    time, acf, err, omega, spectrum, specerr = compute_acf_xyz(
        str(path),
        4,
        block_length=16,
        labels=["H"],
        timestep=0.5,
        spectral_windowing=window,
        compute_derivative=derivative,
    )
    if derivative:
        data = np.gradient(data, axis=0) / 0.5
    expected = (
        np.array(
            [
                np.mean(np.sum(data[: len(data) - k] * data[k:], axis=1))
                for k in range(5)
            ]
        )
        * 0.5
        / (2 * np.pi)
    )
    np.testing.assert_allclose(acf, expected, atol=1e-12)
    np.testing.assert_allclose(time, np.arange(5) * 0.5)
    np.testing.assert_allclose(err, 0, atol=1e-14)
    np.testing.assert_allclose(specerr, 0, atol=1e-14)
    assert spectrum.shape == omega.shape


@pytest.mark.parametrize("stride", [1, 3])
@pytest.mark.parametrize("block_length", [16, 17])
def test_accumulated_correlation_matches_direct_sum(stride, block_length):
    data = np.random.default_rng(0).normal(size=(2 * block_length * stride, 5, 3))
    accumulator = AutocorrelationAccumulator(
        4, timestep=0.5, stride=stride, block_length=block_length
    )
    for frame in data:
        accumulator.add(frame)
    time, acf = accumulator.results()[:2]

    assert accumulator.nblocks == 2
    blocks = data[::stride].reshape(2, block_length, 5, 3)
    expected = [
        np.mean(np.sum(blocks[:, : block_length - k] * blocks[:, k:], axis=3))
        for k in range(5)
    ]
    dt = 0.5 * stride
    np.testing.assert_allclose(acf, np.array(expected) * dt / (2 * np.pi), atol=1e-12)
    np.testing.assert_allclose(time, np.arange(5) * dt)


def test_spectrum_convolution_helpers_match_kernel():
    omega = np.arange(0, 1000, 8.0)
    spectrum = np.exp(-0.5 * ((omega - 400) / 60) ** 2)
    cp = np.array([[1.0, 0.0], [0.0, 2.0]])
    for c in [None, cp]:
        dp = NARROW_AP + NARROW_AP.T if c is None else NARROW_AP @ c + c @ NARROW_AP.T
        kernel = gle_frequency_kernel(omega, NARROW_AP, dp)
        convoluted = gle_convolute_spectrum(omega, spectrum, NARROW_AP, c)
        np.testing.assert_allclose(convoluted, kernel @ spectrum)
        reference = isra_deconvolute(omega, convoluted, kernel, 50, 10)
        result = gle_deconvolute_spectrum(
            omega, convoluted, NARROW_AP, c, steps=50, stride=10, return_history=True
        )
        for a, b in zip(result, reference):
            np.testing.assert_allclose(a, b)
        np.testing.assert_allclose(
            gle_deconvolute_spectrum(omega, convoluted, NARROW_AP, c, steps=50),
            reference[0],
        )
