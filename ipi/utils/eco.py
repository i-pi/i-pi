"""Open-path Eco springs (Zheng, Manolopoulos and Ceriotti, arXiv:2612.37703)."""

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
    cols = j.shape[1]
    a = np.vstack((j, np.diag(np.sqrt(damping) * scale)))
    b = np.concatenate((-r, np.zeros(cols)))
    if dgels is None:
        # NumPy-only installations can apply Q.T to b in the same factorisation.
        upper = np.linalg.qr(np.column_stack((a, b)), mode="r")
        return np.linalg.solve(upper[:cols, :cols], upper[:cols, cols])
    _, solution, status = dgels(a, b, overwrite_a=True, overwrite_b=True)
    if status:
        raise np.linalg.LinAlgError(f"Open-path Eco DGELS failed with info={status}")
    return solution[:cols]


def _lmfit(u, x, fr, fs, fc, weights):
    """Fit R^2 and S^2 by unconstrained Levenberg-Marquardt in log gaps."""
    y, gaps = map_gaps(u)
    r, obj = _residual(y, x, fr, fs, fc, weights)
    previous, damping = obj, 1e-3
    eps = np.finfo(float).eps
    for _ in range(50000):
        j = _jacobian(y, gaps, x, fr, fs, weights)
        if np.max(np.abs(j.T @ r)) <= 1e-8 and abs(previous - obj) <= 1e-10 * max(
            previous, 1e-30
        ):
            return y, r
        previous = obj
        scale = np.maximum(np.linalg.norm(j, axis=0), 1e-15)
        tol_y = 10 * eps * max(1.0, y.max())
        tol_obj = 10 * len(x) * eps * max(obj, 1e-30)
        for _ in range(60):
            step = _lm_step(j, r, scale, damping)
            trial = u + step
            # Leave headroom for squaring exp(u).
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
                # Both the model and the frequencies have stalled at roundoff.
                return y, r
            rho = (obj - proposed) / predicted if predicted > 0 else -np.inf
            if rho > 1e-4 and proposed < obj:
                u, y, gaps, r, obj = trial, yt, gt, rt, proposed
                if rho > 0.75:
                    damping = max(1e-15, damping / 3)
                elif rho < 0.25:
                    damping *= 2
                break
            damping *= 4
        else:
            raise RuntimeError("Open-path Eco fit failed to find a descent step.")
    raise RuntimeError("Open-path Eco fit exceeded the iteration limit.")


def eco_o_eva(nbeads, xmax):
    """Return fitted open-chain omega_k/omega_P, including the zero centroid."""
    fc = eco_o_kernel(nbeads, xmax)
    if nbeads == 1:
        return np.zeros(1)
    if xmax > 1000:
        raise ValueError("Open-path Eco requires at most 10000 midpoint nodes.")
    m = int(np.ceil(10 * xmax))
    x = (np.arange(m) + 0.5) * (xmax / m)
    fr, fs = _targets(x)
    k = np.arange(1, nbeads)
    # Only odd modes move the two endpoints apart.
    weights = 8 * np.cos(k * np.pi / (2 * nbeads)) ** 2 * (k % 2)
    # Start from the open-path Matsubara frequencies y_k = k*pi.
    gaps = np.pi * k
    gaps[2:] -= gaps[:-2]
    y, r = _lmfit(np.log(gaps), x, fr, fs, fc, weights)
    info(
        " @nmtransform: Open-path Eco fit for nbeads=%d, xmax=%g: "
        "rms fractional errors in R^2 = %g and S^2 = %g"
        % (nbeads, xmax, np.sqrt(np.mean(r[:m] ** 2)), np.sqrt(np.mean(r[m:] ** 2))),
        verbosity.low,
    )
    return np.concatenate(([0.0], y / nbeads))
