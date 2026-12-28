"""
Utility functions to work with generalized Langevin equations
in the "pseudo-Markovian" formulation. See
Ceriotti, Bussi and Parrinello JCTC (2010) http://doi.org/10.1021/ct900563s
for the notation and basic equations
"""

import numpy as np
from ipi.inputs.simulation import InputSimulation
from ipi.utils.io.inputs import io_xml
from ipi.utils.messages import info, verbosity


def get_gle_matrices(ipi_input, time_scaling=1.0):
    """
    Returns the free-particle matrices (Ap, Cp, Dp) of the thermostat of the
    first system of an i-PI XML input (or restart) file: the drift matrix
    times time_scaling, the covariance divided by kT, and
    Dp = Ap Cp + Cp Ap^T. The simulation is bound, without opening sockets
    or output files, so that matrices that depend on the temperature or the
    time step (mode='smart') are those used in the run. For the Langevin
    thermostats the friction is 1/tau, and for nm_gle the matrices are those
    of the centroid.
    """

    # opens & parses the i-pi input file
    ifile = open(ipi_input, "r")
    xmlrestart = io_xml.xml_parse_file(ifile)
    ifile.close()

    isimul = InputSimulation()
    isimul.parse(xmlrestart.fields[0][1])
    simul = isimul.fetch()
    # binds the simulation (also one that is finished), without opening sockets
    # or outputs, so that the thermostat has its temperature and time step
    simul.tsteps = max(simul.tsteps, simul.step + 1)
    simul.bind(read_only=True)

    # reads the drift and covariance matrices from the thermostat
    ttype = str(type(simul.syslist[0].motion.thermostat).__name__)
    kbT = float(simul.syslist[0].motion.thermostat.temp)

    if ttype in ["ThermoGLE", "ThermoSmart"]:
        Ap = simul.syslist[0].motion.thermostat.A * time_scaling
        Cp = simul.syslist[0].motion.thermostat.C / kbT
        Dp = np.dot(Ap, Cp) + np.dot(Cp, Ap.T)
    elif ttype == "ThermoNMGLE":
        Ap = simul.syslist[0].motion.thermostat.A[0] * time_scaling
        Cp = simul.syslist[0].motion.thermostat.C[0] / kbT
        Dp = np.dot(Ap, Cp) + np.dot(Cp, Ap.T)
    elif ttype == "ThermoLangevin" or ttype == "ThermoPILE_L":
        Ap = (
            np.asarray([1.0 / simul.syslist[0].motion.thermostat.tau]).reshape((1, 1))
            * time_scaling
        )
        Cp = np.asarray([1.0]).reshape((1, 1))
        Dp = np.dot(Ap, Cp) + np.dot(Cp, Ap.T)
    else:
        raise Exception(
            "GLE thermostat not found. The allowed thermostats are gle, smart, nm_gle, langevin and pile_l."
        )
    return Ap, Cp, Dp


def Aqp(omega_0, Ap):
    """Given the free particle Ap matrix and the frequency
    of a harmonic oscillator, computes the full drift matrix
    for an Ornstein-Uhlenbeck process describing the dynamics
    of (q,p,s)."""

    dAqp = np.zeros(np.asarray(Ap.shape) + 1)
    dAqp[1, 0] = -np.power(omega_0, 2)
    dAqp[0, 1] = 1
    dAqp[1:, 1:] = Ap

    return dAqp


def Dqp(omega_0, Dp):
    """Given the free particle Dp matrix and the frequency of
    the harmonic oscillator, computes the full D matrix
    for an Ornstein-Uhlenbeck process describing the dynamics
    of (q,p,s)."""

    dDqp = np.zeros(np.asarray(Dp.shape) + 1)
    dDqp[1:, 1:] = Dp

    return dDqp


# def Cqp(omega_0, Ap, Dp):
#    """Given the free particle Ap and Dp matrices and the frequency of the harmonic oscillator, computes the full covariance matrix."""
#    dAqp = Aqp(omega_0, Ap)
#    dDqp = Dqp(omega_0, Dp)
#    return sp.solve_continuous_are(
#        -dAqp, np.zeros(dAqp.shape), dDqp, np.eye(dAqp.shape[-1])
#    )


def Cqp(omega0, dAqp, dDqp):
    """Computes the covariance for (q,p,s), given the drift and squared diffusion matrices
    A and D for the full state vector."""
    # "stabilizes" the calculation by removing the trivial dependence of <a^2> on omega0 until the very end
    dAqp = dAqp.copy()
    dDqp = dDqp.copy()
    # works with q' = omega0 q
    dAqp[0, :] *= omega0
    dAqp[:, 0] /= omega0
    dDqp[0, :] *= omega0
    dDqp[:, 0] *= omega0

    # solve "a la MC thesis" using just numpy
    a, omat = np.linalg.eig(dAqp)
    oinv = np.linalg.inv(omat)
    W = np.dot(np.dot(oinv, dDqp), oinv.T)
    for i in range(len(W)):
        for j in range(len(W)):
            W[i, j] /= a[i] + a[j]
    nC = np.real(np.dot(omat, np.dot(W, omat.T)))

    nC[:, 0] /= omega0
    nC[0, :] /= omega0
    return nC


def gle_frequency_kernel(omega, Ap, Dp):
    """Given an evenly-spaced, increasing grid of frequencies omega and the
    free-particle GLE matrices Ap and Dp, returns the kernel K[i, j]: the
    velocity spectrum of a harmonic oscillator of frequency omega[j]
    thermostatted with the GLE, averaged over the bin of width dw centered on
    omega[i] and multiplied by dw. Each column sums to the weight of the
    oscillator that falls within the grid, except that a bin centered on zero
    frequency is cut there, and so counts its half twice."""

    omega = np.asarray(omega, float)
    dw = abs(omega[1] - omega[0])
    ngrid = len(omega)
    dKer = np.zeros((ngrid, ngrid), float)
    omlist = omega.copy()
    omlist[0] = max(omlist[0], dw * 1e-1)  # can't handle zero frequency
    # each element is the average over the bin centered on omega (cut at zero
    # frequency), so that lines narrower than the grid spacing keep their weight
    lo = np.clip(omega - 0.5 * dw, 0, None)[:, None]
    hi = (omega + 0.5 * dw)[:, None]

    # outer loop over the physical frequency
    for y, omega_0 in enumerate(omlist):
        # works in "scaled coordinates" to stabilize the machinery for small or large omegas
        dAqp = Aqp(omega_0, Ap) / omega_0
        dDqp = Dqp(omega_0, Dp) / omega_0
        dCqp = Cqp(omega_0, dAqp, dDqp)

        # diagonalizes dAqp, so that the spectrum is a sum of terms
        # c w / (w^2 + (omega/omega_0)^2), that are integrated analytically
        w, omat = np.linalg.eig(dAqp)
        oinv = np.linalg.inv(omat)

        c = omat[1, :] * np.dot(oinv, dCqp)[:, 1]
        integral = np.real(
            (c * (np.arctan(hi / omega_0 / w) - np.arctan(lo / omega_0 / w))).sum(
                axis=1
            )
        )
        dKer[:, y] = integral / (hi - lo)[:, 0]

    # rounding can give tiny negative values
    return np.clip(dKer, 0, None) * dw * 2.0 / np.pi


def isra_deconvolute(omega, y, ker, steps=100, stride=None):
    """Given the an ACF spectrum computed from a thermostatted trajectories, the range of frequencies, and
    the kernel function that describes the oscillator dynamics for the same GLE parameters,
    reconstructs the vibration density of states of a NVE dynamics of the same system"""

    if stride is None:
        stride = max(steps // 10, 1)
    f = y.copy()
    CT = ker.T
    CTC = np.dot(ker.T, ker)

    spectra = []
    errors = []
    laplas = []
    for i in range(steps):
        f = f * np.dot(CT, y) / np.dot(CTC, f)
        if np.fmod(i, stride) == 0 and i != 0:
            cnvg = np.asarray(
                (
                    np.linalg.norm((np.dot(ker, f) - y)) ** 2,
                    np.linalg.norm(np.gradient(np.gradient(f))) ** 2,
                )
            )
            info(f"# error, laplacian =   {cnvg[0]}, {cnvg[1]}", verbosity.low)
            errors.append(cnvg[0])
            laplas.append(cnvg[1])
            spectra.append(f.copy())

    return f, np.asarray(spectra), np.asarray(errors), np.asarray(laplas)


def _gle_spectrum_kernel(omega, Ap, Cp):
    """The frequency kernel for a GLE with drift matrix Ap and (free-particle,
    unit temperature) covariance Cp, that defaults to the canonical one."""

    Ap = np.asarray(Ap, float)
    Cp = np.eye(len(Ap)) if Cp is None else np.asarray(Cp, float)
    return gle_frequency_kernel(omega, Ap, np.dot(Ap, Cp) + np.dot(Cp, Ap.T))


def gle_convolute_spectrum(omega, spectrum, Ap, Cp=None):
    """Predicts the velocity spectrum of a simulation thermostatted with a GLE,
    given that of the unperturbed dynamics, in the harmonic approximation.

    :param omega: an evenly-spaced grid of frequencies
    :param spectrum: the (mass-scaled) velocity spectrum on that grid
    :param Ap: the drift matrix of the GLE, in the same units as omega
    :param Cp: Optional, the covariance of the GLE divided by kT. The
        default is the identity, which is the case of canonical sampling
    """

    return np.dot(_gle_spectrum_kernel(omega, Ap, Cp), spectrum)


def gle_deconvolute_spectrum(
    omega, spectrum, Ap, Cp=None, steps=500, stride=None, return_history=False
):
    """Removes the effect of a GLE thermostat from a velocity spectrum, to
    recover that of the unperturbed dynamics, as in Rossi, Kapil, Ceriotti,
    JCP (2018). The spectrum should not be negative.

    :param omega: an evenly-spaced grid of frequencies
    :param spectrum: the (mass-scaled) velocity spectrum on that grid
    :param Ap: the drift matrix of the GLE, in the same units as omega
    :param Cp: Optional, the covariance of the GLE divided by kT. The
        default is the identity, which is the case of canonical sampling
    :param steps: the number of iterations: more iterations give a sharper,
        but noisier, spectrum
    :param stride: how often the intermediate results are stored
    :param return_history: if True, also returns the spectra, the residuals
        and the squared norms of the second derivative stored every stride
    """

    result = isra_deconvolute(
        omega, spectrum, _gle_spectrum_kernel(omega, Ap, Cp), steps, stride
    )
    return result if return_history else result[0]
