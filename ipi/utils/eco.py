"""Open-path Eco springs for nuclear momentum distributions.

Fit both harmonic observables of the truncated open chain (Zheng,
Manolopoulos and Ceriotti, arXiv:2612.37703). The fit runs on the host,
outside the MD loop. The closed-ring fit lives in nmtransform.
"""

# This file is part of i-PI.
# See the "licenses" directory for full license information.

import numpy as np

from ipi.utils.messages import info, verbosity

try:
    from scipy.linalg.lapack import dgels
except ImportError:
    dgels = None

__all__ = ["eco_o_eva", "eco_o_kernel"]


def eco_o_kernel(nbeads, xmax):
    """Variance of the endpoint kernel, in units of beta*hbar**2/mass."""
    if (
        not isinstance(nbeads, (int, np.integer))
        or nbeads < 1
        or not np.isfinite(xmax)
        or xmax <= 0
    ):
        raise ValueError("Eco requires a positive bead count and finite positive xmax.")
    return 2 * np.tanh(xmax / (2 * nbeads)) / xmax


def map_gaps(u):
    """Map unconstrained log gaps to y_k = beta*hbar*omega_k, starting at k=1."""
    gaps = np.exp(u)
    y = np.empty_like(gaps)
    # Odd and even k form separate sequences. Their frequencies may cross.
    for parity in (0, 1):
        y[parity::2] = np.cumsum(gaps[parity::2])
    return y, gaps


def _targets(x):
    """Exact harmonic mean-square radius of gyration and endpoint variance."""
    # Avoid cancellation in x*coth(x) - 1 at low frequencies.
    small = x < 0.05
    z = x[small] ** 2
    a = x[~small]
    fr = np.empty_like(x)
    fr[small] = 1 / 6 - z / 90 + z**2 / 945 - z**3 / 9450 + z**4 / 93555
    fr[~small] = (a / np.tanh(a) - 1) / (2 * a**2)
    return fr, 2 * np.tanh(x / 2) / x


def _residual(y, x, fr, fs, fc, weights):
    """Stack fractional R^2 and S^2 residuals and return their mean square Q/2."""
    d = 1 / (x[:, None] ** 2 + y**2)
    r = np.concatenate((d.sum(axis=1) / fr - 1, (fc + d @ weights) / fs - 1))
    return r, np.mean(r**2)


def _jacobian(y, gaps, x, fr, fs, weights):
    """Derivative of both blocks of residuals with respect to the log gaps."""
    dy = -2 * y / (x[:, None] ** 2 + y**2) ** 2
    j = np.vstack((dy / fr[:, None], dy * weights / fs[:, None]))
    # dy_k/du_i = exp(u_i) for k >= i of the same parity, zero otherwise.
    for parity in (0, 1):
        block = j[:, parity::2]
        block[:] = np.cumsum(block[:, ::-1], axis=1)[:, ::-1]
    return j * gaps


def _lm_step(j, r, scale, damping):
    """Solve [J; sqrt(lambda) D] step = [-r; 0] by QR without forming J.T @ J."""
    rows, cols = j.shape
    a = np.zeros((rows + cols, cols), order="F")
    a[:rows] = j
    np.fill_diagonal(a[rows:], np.sqrt(damping) * scale)
    b = np.zeros(rows + cols)
    b[:rows] = -r
    if dgels is None:
        # NumPy-only installations can apply Q.T to b in the same factorisation.
        upper = np.linalg.qr(np.column_stack((a, b)), mode="r")
        return np.linalg.solve(upper[:cols, :cols], upper[:cols, cols])
    _, solution, status = dgels(a, b, overwrite_a=True, overwrite_b=True)
    if status:
        raise np.linalg.LinAlgError(f"Open-path Eco DGELS failed with info={status}")
    return solution[:cols]


def lmfit(nbeads, xmax, y0=None, ngrid=None, maxiter=50000):
    """Fit the P-1 non-centroid modes by unconstrained Levenberg-Marquardt.

    Start from Matsubara frequencies or supplied dimensionless frequencies
    y0. Return the fitted y and diagnostics for the midpoint quadrature.
    Status 0 denotes convergence, 1 a failed step and 2 the iteration limit.
    """
    fc = eco_o_kernel(nbeads, xmax)
    if nbeads < 2:
        raise ValueError("Open-path Eco fitting requires at least two beads.")
    if ngrid is None and xmax > 1000:
        raise ValueError("Open-path Eco requires at most 10000 midpoint nodes.")
    m = int(np.ceil(10 * xmax)) if ngrid is None else ngrid
    if not isinstance(m, (int, np.integer)) or not 1 <= m <= 10000:
        raise ValueError("Open-path Eco requires 1 to 10000 midpoint nodes.")
    x = (np.arange(m) + 0.5) * (xmax / m)
    fr, fs = _targets(x)
    k = np.arange(1, nbeads)
    # Only antisymmetric modes move the outermost beads apart.
    weights = 8 * np.cos(k * np.pi / (2 * nbeads)) ** 2 * (k % 2)
    y = np.pi * k if y0 is None else np.asarray(y0, dtype=float)
    if y.shape != k.shape or not np.isfinite(y).all():
        raise ValueError("Expected P-1 finite starting frequencies.")
    gaps = y.copy()
    gaps[2:] -= y[:-2]
    if np.any(gaps <= 0):
        raise ValueError("Initial gaps must be positive within each parity.")
    u = np.log(gaps)
    y, gaps = map_gaps(u)
    r, obj = _residual(y, x, fr, fs, fc, weights)
    previous, damping = obj, 1e-3
    eps = np.finfo(float).eps
    status = 2
    iterations = 0
    for iteration in range(maxiter):
        j = _jacobian(y, gaps, x, fr, fs, weights)
        if np.max(np.abs(j.T @ r)) <= 1e-8 and abs(previous - obj) <= 1e-10 * max(
            previous, 1e-30
        ):
            status = 0
            break
        previous = obj
        scale = np.maximum(np.linalg.norm(j, axis=0), 1e-15)
        tol_y = 10 * eps * max(1.0, y.max())
        tol_obj = 10 * m * eps * max(obj, 1e-30)
        for _ in range(60):
            step = _lm_step(j, r, scale, damping)
            trial = u + step
            # Leave headroom for squaring exp(u). This is an overflow
            # safeguard on trial steps, independent of the physical cutoff.
            if not np.isfinite(trial).all() or trial.max() > 340:
                damping *= 4
                continue
            yt, gt = map_gaps(trial)
            rt, proposed = _residual(yt, x, fr, fs, fc, weights)
            predicted = np.mean(r**2 - (r + j @ step) ** 2)
            if (
                np.max(np.abs(yt - y)) <= tol_y
                and abs(proposed - obj) <= tol_obj
                and abs(predicted) <= tol_obj
            ):
                # The linear model and the frequencies have both stalled at roundoff.
                status = 0
                break
            rho = (obj - proposed) / predicted if predicted > 0 else -np.inf
            if rho > 1e-4 and proposed < obj:
                u, y, gaps, r, obj = trial, yt, gt, rt, proposed
                iterations = iteration + 1
                if rho > 0.75:
                    damping = max(1e-15, damping / 3)
                elif rho < 0.25:
                    damping *= 2
                break
            damping *= 4
        else:
            status = 1
        if status != 2:
            break

    return y, {
        "status": status,
        "iterations": iterations,
        "ngrid": m,
        "objective_Q": 2 * obj,
        "rms_gyration": np.sqrt(np.mean(r[:m] ** 2)),
        "rms_endpoint": np.sqrt(np.mean(r[m:] ** 2)),
        "kernel_u": fc,
    }


def eco_o_eva(nbeads, xmax, y0=None, ngrid=None):
    """Return omega_k/omega_P in open-chain mode order, including the centroid."""
    if nbeads == 1:
        eco_o_kernel(nbeads, xmax)
        return np.zeros(1)
    y, report = lmfit(nbeads, xmax, y0=y0, ngrid=ngrid)
    if report["status"] != 0:
        raise RuntimeError(
            f"Open-path Eco fit failed for P={nbeads}, xmax={xmax:g}: {report}"
        )
    info(
        " @nmtransform: Open-path Eco fit for nbeads=%d, xmax=%g: "
        "rms fractional errors in R^2 = %g and S^2 = %g"
        % (nbeads, xmax, report["rms_gyration"], report["rms_endpoint"]),
        verbosity.low,
    )
    return np.concatenate(([0.0], y / nbeads))
