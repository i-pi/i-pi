"""Classes that deal with constant temperature simulations.

Contains the algorithms which propagate the thermostatting steps in the constant
temperature ensembles. Includes the GLE thermostat, which can be used to
run PI+GLE dynamics, reducing the number of path integral beads required.
"""

# This file is part of i-PI.
# i-PI Copyright (C) 2014-2015 i-PI developers
# See the "licenses" directory for full license information.


import math

import numpy as np

from ipi.utils.array_backend import xp, xp_size, to_numpy
from ipi.utils.jit import compiled
from ipi.utils.depend import *
from ipi.utils.units import *
from ipi.utils.mathtools import matrix_exp, stab_cholesky, root_herm
from ipi.utils.prng import Random
from ipi.utils.smartgle import smart_gle_A, smart_gle_range
from ipi.utils.messages import verbosity, warning, info
from ipi.engine.normalmodes import NormalModes

__all__ = [
    "Thermostat",
    "ThermoLangevin",
    "ThermoFFL",
    "ThermoPILE_L",
    "ThermoPILE_G",
    "ThermoSVR",
    "ThermoGLE",
    "ThermoSmart",
    "ThermoNMGLE",
    "ThermoNMGLEG",
    "ThermoCL",
    "MultiThermo",
]


class Thermostat:
    """Base thermostat class.

    Gives the standard methods and attributes needed in all the thermostat
    classes.

    Attributes:
       prng: A pseudo random number generator object.
       ndof: The number of degrees of freedom that the thermostat will be
          attached to.

    Depend objects:
       dt: The time step used in the algorithms. Depends on the simulation dt.
       temp: The simulation temperature. Higher than the system temperature by
          a factor of the number of beads. Depends on the simulation temp.
       ethermo: The total energy exchanged with the bath due to the thermostat.
       p: The momentum vector that the thermostat is coupled to. Depends on the
          beads p object.
       m: The mass vector associated with p. Depends on the beads m object.
       sm: The square root of the mass vector.
    """

    def __init__(self, temp=1.0, dt=1.0, ethermo=0.0):
        """Initialises Thermostat.

        Args:
           temp: The simulation temperature. Defaults to 1.0.
           dt: The simulation time step. Defaults to 1.0.
           ethermo: The initial heat energy transferred to the bath.
              Defaults to 0.0. Will be non-zero if the thermostat is
              initialised from a checkpoint file.
        """

        self.temp_ = depend_value(name="temp", value=temp)
        self.dt_ = depend_value(name="dt", value=dt)
        self.ethermo_ = depend_value(name="ethermo", value=ethermo)

    def bind(
        self,
        beads=None,
        atoms=None,
        pm=None,
        nm=None,
        prng=None,
        fixdof=None,
        fixcom=None,
    ):
        """Binds the appropriate degrees of freedom to the thermostat.

        This takes an object with degrees of freedom, and makes their momentum
        and mass vectors members of the thermostat. It also then creates the
        objects that will hold the data needed in the thermostat algorithms
        and the dependency network.

        Args:
           beads: An optional beads object to take the mass and momentum vectors
              from.
           atoms: An optional atoms object to take the mass and momentum vectors
              from.
           pm: An optional pair of depend arrays holding the momenta and the
              masses to be thermostatted (e.g. those of a barostat).
           prng: An optional pseudo random number generator object. Defaults to
              Random().
           fixdof: An optional integer which can specify the number of constraints
              applied to the system. Defaults to zero.
           fixcom: An optional boolean which keeps info whether the COM was fixed.

        Raises:
           TypeError: Raised if no appropriate degree of freedom or object
              containing a momentum vector is specified for
              the thermostat to couple to.
        """

        if prng is None:
            warning(
                "Initializing thermostat from standard random PRNG", verbosity.medium
            )
            self.prng = Random()
        else:
            self.prng = prng

        if beads is not None:
            self.p_ = beads.p_.flatten()
            self.m_ = beads.m3_.flatten()
        elif atoms is not None:
            self.p_ = atoms.p_
            self.m_ = atoms.m3_
        elif pm is not None:
            # the momenta keep their shape, e.g. one row per normal mode for the
            # PILE thermostats
            self.p_ = pm[0]
            self.m_ = pm[1]
        else:
            raise TypeError(
                "Thermostat.bind expects either Beads, Atoms, NormalModes, or a (p,m) tuple to bind to"
            )

        if fixdof is None:
            self.ndof = xp_size(self.p)
        else:
            self.ndof = float(xp_size(self.p) - fixdof)

        self.sm_ = depend_array(
            name="sm",
            value=np.zeros(tuple(self.m.shape)),
            func=self.get_sm,
            dependencies=[self.m_],
        )

    def get_sm(self):
        """Retrieves the square root of the mass matrix.

        Returns:
           A vector of the square root of the mass matrix with one value for
           each degree of freedom.
        """

        return xp.sqrt(self.m)

    def step(self):
        """Dummy thermostat step."""

        pass


dproperties(Thermostat, ["temp", "dt", "ethermo", "p", "m", "sm", "dt"])


@compiled
def _langevin_step(p, t_on_sm, T2, S, noise, sm):
    """Returns the momenta after a Langevin step, and the energy given to the
    thermostat. The momenta can have several rows (e.g. normal modes), with
    T2 and S columns with one value per row."""

    # goes in a single step to mass scaled coordinates and applies damping
    p = p * t_on_sm

    # must correct for the "pre-damping", with the T of each row
    if p.ndim == 1:
        deltah = (p @ p) / T2
    else:
        # sums over the rows, which compiled steps merge with the other operations
        deltah = ((p * p).sum(axis=1, keepdims=True) / T2).sum()

    p = p + S * noise  # random part (in ms coordinates)
    flat = p if p.ndim == 1 else p.reshape(-1)
    deltah = deltah - flat @ flat  # new energy

    return p * sm, deltah * 0.5  # back to physical momentum


class ThermoLangevin(Thermostat):
    """Represents a langevin thermostat.

    Depend objects:
       tau: Thermostat damping time scale. Larger values give a less strongly
          coupled thermostat. A scalar, or a column with one value per row of
          the momenta (e.g. per normal mode).
       T: Coefficient of the diffusive contribution of the thermostat, i.e. the
          drift back towards equilibrium. Depends on tau and the time step.
       S: Coefficient of the stochastic contribution of the thermostat, i.e.
          the uncorrelated Gaussian noise. Depends on T and the temperature
          (which can also have one value per row of the momenta).
    """

    def get_T(self):
        """Calculates the coefficient of the overall drift of the velocities, as
        an array of the backend."""

        return xp.asarray(np.exp(-self.dt / self.tau))

    def get_T2(self):
        """Calculates the square of T."""

        return self.T**2

    def get_S(self):
        """Calculates the coefficient of the white noise."""
        return xp.sqrt(Constants.kb * self.temp * (1 - self.T2))

    def get_T_on_sm(self):
        """Calculates the combined mass scaling and thermostat damping."""
        return self.T / self.sm

    def __init__(self, temp=1.0, dt=1.0, tau=1.0, ethermo=0.0):
        """Initialises ThermoLangevin.

        Args:
           temp: The simulation temperature. Defaults to 1.0.
           dt: The simulation time step. Defaults to 1.0.
           tau: The thermostat damping timescale. Defaults to 1.0.
           ethermo: The initial heat energy transferred to the bath.
              Defaults to 0.0. Will be non-zero if the thermostat is
              initialised from a checkpoint file.
        """

        super(ThermoLangevin, self).__init__(temp, dt, ethermo)

        self.tau_ = depend_value(value=tau, name="tau")
        self.T_ = depend_value(
            name="T", func=self.get_T, dependencies=[self.tau_, self.dt_]
        )
        self.T2_ = depend_value(name="T2", func=self.get_T2, dependencies=[self.T_])
        self.S_ = depend_value(
            name="S", func=self.get_S, dependencies=[self.temp_, self.T2_]
        )

    def bind(
        self,
        beads=None,
        atoms=None,
        pm=None,
        nm=None,
        prng=None,
        fixdof=None,
        fixcom=None,
    ):
        """Binds the appropriate degrees of freedom to the thermostat."""

        super(ThermoLangevin, self).bind(beads, atoms, pm, nm, prng, fixdof, fixcom)

        self.T_on_sm_ = depend_value(
            name="T_on_sm", func=self.get_T_on_sm, dependencies=[self.T_, self.sm_]
        )

    def step(self):
        """Updates the bound momentum vector with a langevin thermostat."""

        # This performs the following steps
        # p <- p*exp(-dt/tau)+xi sqrt(C(1-exp-2dt/tau))
        # where dt is the thermostat time step (half of the MD step)
        # and C is the equilibrium fluctuations. to have a single
        # coefficient (and facilitate computing the kinetic energy)
        # the change in kinetic energy is computed to accumulate the work made
        # by the thermostat

        p = self.p
        noise = self.prng.gvec(p.shape)
        p, deltah = _langevin_step(p, self.T_on_sm, self.T2, self.S, noise, self.sm)
        self.p_[:] = p
        self.ethermo += deltah


dproperties(ThermoLangevin, ["tau", "T", "T2", "S", "T_on_sm"])


class ThermoPILE_L(Thermostat):
    """Represents a PILE thermostat with a local centroid thermostat.

    A Langevin thermostat acts on the normal modes, with the time scale `tau`
    for the centroid and `tauk` for the other modes. PILE_G binds a separate
    thermostat to the centroid (see `bind_centroid`).

    Attributes:
       nm: A normal modes object to attach the thermostat to.
       prng: Random number generator used in the stochastic integration
          algorithms.
       _centroid: The separate thermostat of the centroid, or None.
       _modes: The Langevin thermostat of the normal modes (but the centroid,
          if it has a separate thermostat), or None if there are none.

    Depend objects:
       tau: Centroid thermostat damping time scale. Larger values give a
          less strongly coupled centroid thermostat.
       tauk: Thermostat damping time scale for the non-centroid normal modes.
          Depends on the ring polymer spring constant, and thus the simulation
          temperature.
       pilescale: A float used to reduce the intensity of the PILE thermostat if
          required.
    """

    def __init__(self, temp=1.0, dt=1.0, tau=1.0, ethermo=0.0, scale=1.0, pilect=0.0):
        """Initialises ThermoPILE_L.

        Args:
           temp: The simulation temperature. Defaults to 1.0.
           dt: The simulation time step. Defaults to 1.0.
           tau: The centroid thermostat damping timescale. Defaults to 1.0.
           ethermo: The initial conserved energy quantity. Defaults to 0.0. Will
              be non-zero if the thermostat is initialised from a checkpoint file.
           scale: A float used to reduce the intensity of the PILE thermostat if
              required.
           pilect: centroid mode temperature (if different from ensemble and set by input).
              Default of 0.0 means it is not used and all modes have equal temperatures.
        """

        super().__init__(temp, dt, ethermo)
        self.tau_ = depend_value(value=tau, name="tau")
        self.pilescale_ = depend_value(value=scale, name="pilescale")
        self.pilect_ = depend_value(value=pilect, name="pilect")
        self.npilect_ = depend_value(
            func=self.get_npilect, name="npilect", dependencies=[self.pilect_]
        )

    def bind(
        self,
        beads=None,
        atoms=None,
        pm=None,
        nm=None,
        prng=None,
        fixdof=None,
        fixcom=None,
    ):
        """Binds the appropriate degrees of freedom to the thermostat.

        This takes a normal modes object, and makes its momentum and mass
        vectors members of the thermostat. It also then creates the objects
        that will hold the data needed in the thermostat algorithms and the
        dependency network.

        Args:
           nm: A normal mode object to take the mass and momentum vectors from.
           prng: An optional pseudo random number generator object. Defaults to
              Random().
           fixdof: An optional integer which can specify the number of constraints
              applied to the system, for a separate thermostat of the centroid.
           fixcom: An optional boolean which keeps info whether the COM was fixed.

        Raises:
           TypeError: Raised if no normal modes object is given.
        """

        if nm is None or not type(nm) is NormalModes:
            raise TypeError(
                "ThermoPILE_L.bind expects a NormalModes argument to bind to"
            )
        if prng is None:
            self.prng = Random()
        else:
            self.prng = prng

        prev_ethermo = self.ethermo
        self.nm = nm

        self.tauk_ = depend_array(
            name="tauk",
            value=np.zeros(nm.nbeads - 1, float),
            func=self.get_tauk,
            dependencies=[self.pilescale_, nm.dynomegak_],
            host=True,
        )

        self._centroid = self.bind_centroid(nm, fixdof, fixcom)

        # a single Langevin thermostat acts on all the normal modes but a
        # centroid with a separate thermostat, with one time scale and
        # temperature per mode
        first = 0 if self._centroid is None else 1
        self._modes = None
        if nm.nbeads > first:
            t = ThermoLangevin()
            t.bind(pm=(nm.pnm_[first:], nm.dynm3_[first:]), prng=self.prng)
            dpipe(self.dt_, t.dt_)
            dsetfunc(t.tau_, lambda: self.get_taus()[first:], [self.tau_, self.tauk_])
            dsetfunc(
                t.temp_,
                lambda: self.get_temps()[first:],
                [self.temp_, self.npilect_],
            )
            self._modes = t

        # the energy is the sum of those of the thermostats, and the energy
        # stored before binding goes to the first one
        parts = self._parts()
        parts[0].ethermo = prev_ethermo
        dsetfunc(self.ethermo_, self.get_ethermo, [t.ethermo_ for t in parts])

    def bind_centroid(self, nm, fixdof, fixcom):
        """Returns the separate thermostat of the centroid, bound to it: None,
        as the Langevin thermostat of PILE_L also acts on the centroid."""

        return None

    def _parts(self):
        """Returns the thermostats of the centroid (if separate) and of the
        normal modes, in the order of their steps."""

        return [t for t in (self._centroid, self._modes) if t is not None]

    def get_tauk(self):
        """Computes the thermostat damping time scale for the non-centroid
        normal modes.

        Returns:
           An array with the damping time scales for the non-centroid modes.
        """

        # Also include an optional scaling factor to reduce the intensity of NM thermostats
        dynomegak = to_numpy(self.nm.dynomegak)
        return 1.0 / (2 * self.pilescale * dynomegak[1:])

    def get_taus(self):
        """Returns the damping time scales of all the normal modes, as a column:
        tau for the centroid, tauk for the others."""

        return np.concatenate([[self.tau], self.tauk])[:, np.newaxis]

    def get_temps(self):
        """Returns the temperatures of all the normal modes, as a column of the
        array backend: npilect for the centroid if it is set, temp otherwise."""

        temps = np.full((self.nm.nbeads, 1), self.temp)
        if self.pilect > 0.0:
            temps[0] = self.npilect
        return xp.asarray(temps)

    def get_ethermo(self):
        """Computes the total energy transferred to the heat bath for all the
        thermostats.
        """

        return sum(t.ethermo for t in self._parts())

    def get_npilect(self):
        """Multiplies centroid temperature by nbeads"""
        return self.nm.nbeads * self.pilect

    def step(self):
        """Updates the bound momentum vector with a PILE thermostat."""

        # the thermostat of the centroid draws its random numbers first
        for t in self._parts():
            t.step()


dproperties(ThermoPILE_L, ["tau", "pilescale", "pilect", "npilect", "tauk"])


@compiled
def _svr_step(p, m, K_target, et, r1, rg):
    """Returns the scaling of the momenta in a stochastic velocity rescaling
    step, and the energy given to the thermostat, given the target kinetic
    energy per degree of freedom K_target and the random numbers r1 (normal)
    and rg (chi-squared with one degree of freedom fewer than p)."""

    K = (p @ (p / m)) * 0.5
    # with zero kinetic energy (p = 0) any finite scaling leaves p unchanged
    ratio = K_target / (K + (K == 0))
    r1, rg = r1[0], rg[0]
    alpha2 = (
        et + ratio * (1 - et) * (r1**2 + rg) + 2.0 * r1 * (ratio * et * (1 - et)) ** 0.5
    )
    flip = r1 + (K / K_target * et / (1 - et)) ** 0.5 < 0
    return alpha2**0.5 * (1 - 2 * flip), K * (1 - alpha2)


class ThermoSVR(Thermostat):
    """Represents a stochastic velocity rescaling thermostat.

    Depend objects:
       tau: Centroid thermostat damping time scale. Larger values give a
          less strongly coupled centroid thermostat.
       K: Scaling factor for the total kinetic energy. Depends on the
          temperature.
       et: Parameter determining the strength of the thermostat coupling.
          Depends on tau and the time step.
    """

    def get_et(self):
        """Calculates the damping term in the propagator, as a scalar of the
        array backend (a numpy scalar, faster than a 0-d array, with numpy)."""

        return xp.asarray(np.exp(-self.dt / self.tau))[()]

    def get_K(self):
        """Calculates the average kinetic energy per degree of freedom, as a
        scalar of the array backend."""
        return xp.asarray(Constants.kb * self.temp * 0.5)[()]

    def __init__(self, temp=1.0, dt=1.0, tau=1.0, ethermo=0.0):
        """Initialises ThermoSVR.

        Args:
           temp: The simulation temperature. Defaults to 1.0.
           dt: The simulation time step. Defaults to 1.0.
           tau: The thermostat damping timescale. Defaults to 1.0.
           ethermo: The initial conserved energy quantity. Defaults to 0.0. Will
              be non-zero if the thermostat is initialised from a checkpoint file.
        """

        super(ThermoSVR, self).__init__(temp, dt, ethermo)

        self.tau_ = depend_value(value=tau, name="tau")
        self.et_ = depend_value(
            name="et", func=self.get_et, dependencies=[self.tau_, self.dt_]
        )
        self.K_ = depend_value(name="K", func=self.get_K, dependencies=[self.temp_])

    def step(self):
        """Updates the bound momentum vector with a stochastic velocity rescaling
        thermostat. See G Bussi, D Donadio, M Parrinello,
        Journal of Chemical Physics 126, 014101 (2007)
        """

        # gets the stochastic term (basically a Gamma distribution for the kinetic energy)
        r1 = self.prng.gvec(1)
        if (self.ndof - 1) % 2 == 0:
            rg = 2.0 * self.prng.gammavec((self.ndof - 1) / 2, 1)
        else:
            rg = (
                2.0 * self.prng.gammavec((self.ndof - 2) / 2, 1)
                + self.prng.gvec(1) ** 2
            )

        alpha, deltah = _svr_step(self.p, self.m, self.K, self.et, r1, rg)
        self.ethermo += deltah
        self.p_ *= alpha


dproperties(ThermoSVR, ["tau", "et", "K"])


class ThermoPILE_G(ThermoPILE_L):
    """Represents a PILE thermostat with a global centroid thermostat.

    Simply replaces the Langevin thermostat for the centroid normal mode with
    a global velocity rescaling thermostat.
    """

    def bind_centroid(self, nm, fixdof, fixcom):
        """Returns a stochastic velocity rescaling thermostat bound to the
        centroid."""

        t = ThermoSVR(temp=1, dt=1, tau=1)

        # the centroid sees one bead's worth of fixed-atom DOFs, plus the
        # COM constraint (which lives entirely on the centroid mode).
        # Even if the construction below allows the formal use of fixcom
        # and fixdof together, that does not make much physical sense
        # and the code currently switches off fixcom automatically if one uses fixdof/fixatoms.
        # Nevertheless if someone really wants to do it in the future, the construction below allows this.
        ncom = 3 if fixcom else 0
        fixdof0 = (fixdof - ncom) // nm.nbeads + ncom

        t.bind(pm=(nm.pnm_[0, :], nm.dynm3_[0, :]), prng=self.prng, fixdof=fixdof0)
        # the centroid has a different temperature, if requested
        if self.pilect > 0.0:
            dpipe(self.npilect_, t.temp_)
        else:
            dpipe(self.temp_, t.temp_)

        dpipe(self.dt_, t.dt_)
        dpipe(self.tau_, t.tau_)
        return t


@compiled
def _gle_step(s, p, sm, T, S, noise):
    """Returns the auxiliary momenta and the momenta after a GLE step, and the
    energy given to the thermostat. The auxiliary momenta s have shape
    (..., ns + 1, n), and the mass-scaled momenta p / sm replace their first
    row; T and S have shape (..., ns + 1, ns + 1), and the leading axes stack
    independent GLEs (e.g. one per normal mode)."""

    s0 = p / sm
    s = xp.concat([s0[..., None, :], s[..., 1:, :]], axis=-2)
    s = T @ s + S @ noise
    s1 = s[..., 0, :]
    return s, s1 * sm, ((s0 * s0).sum() - (s1 * s1).sum()) * 0.5


class ThermoGLE(Thermostat):
    """Represents a generalized Langevin equation thermostat.

    This is similar to a langevin thermostat, in that it uses Gaussian random
    numbers to simulate a heat bath acting on the system, but simulates a
    non-Markovian system by using a Markovian formulation in an extended phase
    space. This allows for a much greater degree of flexibility, and this
    thermostat, properly fitted, can give an approximation to the correct
    quantum ensemble even for a classical, 1-bead simulation. More reasonably,
    using this thermostat allows for a far smaller number of replicas of the
    system to be used, as the convergence of the properties
    of the system is accelerated with respect to number of beads when PI+GLE
    are used in combination. (See M. Ceriotti, D. E. Manolopoulos, M. Parinello,
    J. Chem. Phys. 134, 084104 (2011)).

    Attributes:
       ns: The number of auxilliary degrees of freedom.

    Depend objects:
       A: Drift matrix giving the damping time scales for all the different
          degrees of freedom.
       C: Static covariance matrix.
          Satisfies A.C + C.transpose(A) = B.transpose(B), where B is the
          diffusion matrix, giving the strength of the coupling of the system
          with the heat bath, and thus the size of the stochastic
          contribution of the thermostat.
       T: Matrix for the diffusive contribution of the thermostat, i.e. the
          drift back towards equilibrium. Depends on A and the time step.
       S: Matrix for the stochastic contribution of the thermostat, i.e.
          the uncorrelated Gaussian noise. Depends on C and T.
       s: The momenta, including the ones for the auxilliary degrees of
          freedom, with one row per degree of freedom of the GLE.
    """

    @property
    def ns(self):
        """The number of additional momenta, from the size of the drift matrix."""

        return self.A.shape[-1] - 1

    def get_T(self):
        """Calculates the matrix for the overall drift of the velocities."""

        M = -self.dt * self.A
        # halves the matrix at least 10 times, and until its norm is below
        # one, so that the Taylor series converges
        norm = float(xp.max(xp.sum(xp.abs(M), axis=-1)))
        return matrix_exp(M, nsquare=max(10, math.ceil(math.log2(max(norm, 1.0)))))

    def get_S(self):
        """Calculates the matrix for the coloured noise (a stack of matrices for
        a stack of drift matrices)."""

        T = self.T
        SST = Constants.kb * (self.C - T @ self.C @ xp.matrix_transpose(T))
        # Uses a symetric decomposition rather than Cholesky, since it is more stable
        if SST.ndim == 2:
            return root_herm(SST)
        return xp.stack([root_herm(x) for x in SST])

    def get_C(self):
        """Calculates C from temp (if C is not set explicitly)"""

        return xp.eye(self.ns + 1) * self.temp

    def __init__(self, temp=1.0, dt=1.0, A=None, C=None, ethermo=0.0, s=None):
        """Initialises ThermoGLE.

        Args:
           temp: The simulation temperature. Defaults to 1.0.
           dt: The simulation time step. Defaults to 1.0.
           A: An optional drift matrix, or a depend_value that computes it.
              Defaults to a single value of 1.0.
           C: An optional matrix giving the covariance matrix. Defaults to an
              identity matrix times temperature with the same dimensions as the
              total number of degrees of freedom in the system.
           ethermo: The initial heat energy transferred to the bath.
              Defaults to 0.0. Will be non-zero if the thermostat is
              initialised from a checkpoint file.
           s: The optional initial momenta, including the auxiliary ones,
              used if they have the shape of those of the bound degrees of
              freedom (e.g. from a checkpoint file). Otherwise they are drawn
              in the free-particle limit.
        """

        super(ThermoGLE, self).__init__(temp, dt, ethermo)

        if A is None:
            A = xp.eye(1)
        if isinstance(A, depend_value):
            # a matrix that is computed from other quantities
            self.A_ = A
        else:
            self.A_ = depend_value(value=xp.asarray(A, copy=True), name="A")

        # now, this is tricky. if C is taken from temp, then we want it to be updated
        # as a depend of temp. Otherwise, we want it to be an independent beast.
        if C is None:
            self.C_ = depend_value(
                name="C", func=self.get_C, dependencies=[self.temp_, self.A_]
            )
        else:
            self.C_ = depend_value(value=xp.asarray(C, copy=True), name="C")

        self.T_ = depend_value(
            name="T", func=self.get_T, dependencies=[self.A_, self.dt_]
        )
        self.S_ = depend_value(
            name="S", func=self.get_S, dependencies=[self.C_, self.T_]
        )

        # the momenta of the input, made a depend array when they are bound
        self._s = np.zeros(0) if s is None else s

    def bind(
        self,
        beads=None,
        atoms=None,
        pm=None,
        nm=None,
        prng=None,
        fixdof=None,
        fixcom=None,
    ):
        """Binds the appropriate degrees of freedom to the thermostat.

        This takes an object with degrees of freedom, and makes their momentum
        and mass vectors members of the thermostat. It also then creates the
        objects that will hold the data needed in the thermostat algorithms
        and the dependency network.

        Args:
           beads: An optional beads object to take the mass and momentum vectors
              from.
           atoms: An optional atoms object to take the mass and momentum vectors
              from.
           pm: An optional pair of depend arrays holding the momenta and the
              masses to be thermostatted (e.g. those of a barostat).
           prng: An optional pseudo random number generator object. Defaults to
              Random().
           fixdof: An optional integer which can specify the number of constraints
              applied to the system. Defaults to zero.
           fixcom: An optional boolean which tells whether COM is fixed.

        Raises:
           TypeError: Raised if no appropriate degree of freedom or object
              containing a momentum vector is specified for
              the thermostat to couple to.
        """

        super(ThermoGLE, self).bind(
            beads=beads, atoms=atoms, pm=pm, prng=prng, fixdof=fixdof
        )
        self.bind_s((self.ns + 1, len(self.m)))

    def bind_s(self, shape):
        """Creates the momenta `s` with shape `shape`: those given to the
        thermostat if they have this shape, otherwise drawn in the
        free-particle limit."""

        s = xp.asarray(self._s)
        if tuple(s.shape) == shape:
            info("GLE additional DOFs initialised from input.", verbosity.medium)
        else:
            if xp_size(s) > 0:
                warning(
                    "Mismatch in GLE s array size on restart, will reinitialise to free particle.",
                    verbosity.low,
                )
            info(
                " GLE additional DOFs initialised to the free-particle limit.",
                verbosity.low,
            )
            C = self.C * Constants.kb
            if C.ndim == 2:
                s = stab_cholesky(C) @ self.prng.gvec(shape)
            else:
                # one GLE per row of the momenta
                s = xp.stack([stab_cholesky(c) @ self.prng.gvec(shape[1:]) for c in C])
        self.s_ = depend_array(name="s", value=s)

    def step(self):
        """Updates the bound momentum vector with a GLE thermostat"""

        noise = self.prng.gvec(tuple(self.s.shape))
        s, p, deltah = _gle_step(self.s, self.p, self.sm, self.T, self.S, noise)
        self.s_[:] = s
        self.p_[:] = p
        self.ethermo += deltah


dproperties(ThermoGLE, ["A", "C", "T", "S", "s"])


class ThermoSmart(ThermoGLE):
    """A generalized Langevin equation thermostat for canonical sampling, with
    a drift matrix from a library (see `ipi.utils.smartgle`), that samples
    efficiently a broad range of frequencies around a target one.

    Depend objects:
       target_timescale: The period of the vibrations that are sampled most
          efficiently.
       target_range: The decades of frequency, centered on the target one,
          that are sampled efficiently: 0 and 1 give a white-noise Langevin
          equation. If negative, it is the widest range that does not include
          vibrations with a period shorter than ten time steps of the
          thermostat.
       tau_svr: The time scale of a stochastic velocity rescaling thermostat
          that is applied after each step of the GLE, and relaxes the total
          kinetic energy. Zero switches it off. If negative it is ten time
          steps of the thermostat, and it is switched off if there are fewer
          than 10 degrees of freedom, on which it would act as a strong
          local thermostat.
       A: The drift matrix. Depends on target_timescale, target_range and dt.
       s: The momenta, that are drawn again if their number changes.
    """

    def get_tau(self):
        """The time scale of the velocity rescaling thermostat."""

        return self.tau_svr if self.tau_svr > 0 else 10 * self.dt

    def get_A(self):
        """Selects the drift matrix from the library, for target_range or, if
        it is negative, for the widest range that the time step allows. Warns
        if target_range extends to vibrations that the time step cannot
        describe."""

        widest = smart_gle_range(self.target_timescale, self.dt)
        decades = widest if self.target_range < 0 else self.target_range
        A = smart_gle_A(self.target_timescale, decades)
        if self.target_range < 0:
            info(
                " @ThermoSmart: target_range=%d (%d additional momenta) chosen "
                "for a time step of %.3e atomic_unit: efficient sampling of "
                "periods between %.3e and %.3e atomic_unit."
                % (
                    decades,
                    len(A) - 1,
                    self.dt,
                    self.target_timescale / 10 ** (0.5 * decades),
                    self.target_timescale * 10 ** (0.5 * decades),
                ),
                verbosity.low,
            )
        elif decades > widest:
            warning(
                "The smart thermostat with target_range=%d acts on vibrations "
                "with a period down to %.1e time steps, that the dynamics "
                "cannot describe: this can degrade the sampling and the "
                "conservation of energy. target_range=%d is the largest that "
                "avoids it."
                % (
                    decades,
                    self.target_timescale / 10 ** (0.5 * decades) / self.dt,
                    widest,
                ),
                verbosity.low,
            )
        return xp.asarray(A)

    def __init__(
        self,
        temp=1.0,
        dt=1.0,
        target_timescale=1.0,
        target_range=-1,
        tau_svr=-1.0,
        ethermo=0.0,
        s=None,
    ):
        """Initialises ThermoSmart.

        Args:
           temp: The simulation temperature. Defaults to 1.0.
           dt: The time step of the thermostat. Defaults to 1.0.
           target_timescale: The period of the vibrations that are sampled
              most efficiently.
           target_range: The decades of frequency that are sampled
              efficiently, negative to have them chosen based on the time
              step.
           tau_svr: The time scale of the velocity rescaling thermostat
              applied after the GLE, zero to switch it off and negative to
              have it chosen based on the time step.
           ethermo: The initial heat energy transferred to the bath.
           s: The optional initial momenta, including the auxiliary ones.
        """

        self.tau_svr_ = depend_value(name="tau_svr", value=tau_svr)
        self.target_timescale_ = depend_value(
            name="target_timescale", value=target_timescale
        )
        self.target_range_ = depend_value(name="target_range", value=target_range)
        A = depend_value(
            name="A",
            func=self.get_A,
            dependencies=[self.target_timescale_, self.target_range_],
        )
        super(ThermoSmart, self).__init__(temp, dt, A=A, ethermo=ethermo, s=s)
        # the time step is created by the base class
        ddeps(self.A_, [self.dt_])
        self.tau_ = depend_value(
            name="tau", func=self.get_tau, dependencies=[self.tau_svr_, self.dt_]
        )

    def bind(
        self,
        beads=None,
        atoms=None,
        pm=None,
        nm=None,
        prng=None,
        fixdof=None,
        fixcom=None,
    ):
        """Binds the appropriate degrees of freedom to the thermostat. The
        additional momenta are created when they are first used, since their
        number depends on the time step, that is set afterwards."""

        super(ThermoGLE, self).bind(
            beads=beads, atoms=atoms, pm=pm, prng=prng, fixdof=fixdof
        )

        # global thermostat on the same momenta
        self._svr = ThermoSVR(self.temp, self.dt, self.get_tau())
        self._svr.bind(beads=beads, atoms=atoms, pm=pm, prng=self.prng, fixdof=fixdof)
        dpipe(self.temp_, self._svr.temp_)
        dpipe(self.dt_, self._svr.dt_)
        dpipe(self.tau_, self._svr.tau_)
        # which adds the energy it exchanges to that of this thermostat
        self._svr.ethermo_ = self.ethermo_
        if self.tau_svr < 0 and self.ndof < 10:
            info(
                " @ThermoSmart: no velocity rescaling thermostat for %d "
                "degrees of freedom (set tau_svr to apply it)." % self.ndof,
                verbosity.low,
            )

    def step(self):
        """Applies the GLE, then the velocity rescaling thermostat (if
        tau_svr is not zero, and with at least 10 degrees of freedom if it is
        chosen automatically)."""

        super(ThermoSmart, self).step()
        if self.tau_svr > 0 or (self.tau_svr < 0 and self.ndof >= 10):
            self._svr.step()

    def check_s(self):
        """Creates the additional momenta, from those of the input if they
        have the right shape, and draws them again if their number changed
        (with the time step)."""

        shape = (self.ns + 1, len(self.m))
        if "s_" not in self.__dict__ or tuple(self.s_.get().shape) != shape:
            self.bind_s(shape)
            # the momenta of the input are used only once
            if tuple(np.shape(self._s)) == shape:
                self._s = np.zeros(0)

    @property
    def s(self):
        self.check_s()
        return ThermoGLE.s.fget(self)

    @s.setter
    def s(self, value):
        self.check_s()
        ThermoGLE.s.fset(self, value)


dproperties(ThermoSmart, ["target_timescale", "target_range", "tau_svr"])


class ThermoNMGLE(ThermoGLE):
    """Represents a 'normal-modes' generalized Langevin equation thermostat.

    An extension to the GLE thermostat which is applied in the
    normal modes representation, and which allows to use a different
    GLE for each normal mode. The GLEs of all the modes are applied together,
    with stacks of the matrices of the GLE thermostat.

    Attributes:
       ns: The number of auxilliary degrees of freedom.
       nb: The number of beads.

    Depend objects:
       A: Drift matrices giving the damping time scales for all the different
          degrees of freedom, one for each normal mode.
       C: Static covariance matrices, one for each normal mode.
          Satisfies A.C + C.transpose(A) = B.transpose(B), where B is the
          diffusion matrix, giving the strength of the coupling of the system
          with the heat bath, and thus the size of the stochastic
          contribution of the thermostat.
       s: The momenta, including the auxiliary ones, of each normal mode.
    """

    def get_C(self):
        """Calculates C from temp (if C is not set explicitely)."""

        return xp.stack([xp.eye(self.ns + 1) * self.temp] * self.nb)

    def __init__(self, temp=1.0, dt=1.0, A=None, C=None, ethermo=0.0, s=None):
        """Initialises ThermoNMGLE.

        Args:
           temp: The simulation temperature. Defaults to 1.0.
           dt: The simulation time step. Defaults to 1.0.
           A: An optional stack of drift matrices, one for each normal mode.
              Defaults to a single value of 1.0.
           C: An optional stack of covariance matrices. Defaults to identity
              matrices times the temperature.
           ethermo: The initial heat energy transferred to the bath.
              Defaults to 0.0. Will be non-zero if the thermostat is
              initialised from a checkpoint file.
           s: The optional initial momenta, including the auxiliary ones (see
              ThermoGLE).
        """

        if A is None:
            A = xp.eye(1)[None]
        super(ThermoNMGLE, self).__init__(temp, dt, A, C, ethermo, s)
        self.nb = self.A.shape[0]

    def bind(
        self,
        beads=None,
        atoms=None,
        pm=None,
        nm=None,
        prng=None,
        fixdof=None,
        fixcom=None,
    ):
        """Binds the appropriate degrees of freedom to the thermostat.

        This takes an object with degrees of freedom, and makes their momentum
        and mass vectors members of the thermostat. It also then creates the
        objects that will hold the data needed in the thermostat algorithms
        and the dependency network. Actually, this specific thermostat requires
        being called on a beads object.

        Args:
           nm: An optional normal modes object to take the mass and momentum
              vectors from.
           prng: An optional pseudo random number generator object. Defaults to
              Random().
           fixdof: An optional integer which can specify the number of constraints
              applied to the system. Defaults to zero.
           fixcom: An optional boolean which tells whether the COM is fixed.

        Raises:
           TypeError: Raised if no beads object is specified for
              the thermostat to couple to.
        """

        if nm is None or not type(nm) is NormalModes:
            raise TypeError(
                "ThermoNMGLE.bind expects a NormalModes argument to bind to"
            )

        if nm.mode == "eco":
            raise ValueError(
                "nm_gle thermostats are parameterized for Trotter ring-polymer frequencies "
                "and cannot be used with mode='eco'."
            )

        if nm.nbeads != self.nb:
            raise IndexError(
                "The parameters in nm_gle options correspond to a bead number "
                + str(self.nb)
                + " which does not match the number of beads in the path"
                + str(nm.nbeads)
            )

        # the momenta and masses of the normal modes, one row per mode
        Thermostat.bind(self, pm=(nm.pnm_, nm.dynm3_), prng=prng)
        self.bind_s((self.nb, self.ns + 1, nm.natoms * 3))


class ThermoNMGLEG(ThermoNMGLE):
    """Represents a 'normal-modes' generalized Langevin equation thermostat + SVR.

    An extension to the above NMGLE thermostat which also adds a stochastic
    velocity rescaling to the centroid. Allows kinetic energy as well as
    potential energy sampling optimization.

    Depend objects:
       tau: Thermostat damping time scale. Larger values give a less strongly
          coupled thermostat.
    """

    def __init__(self, temp=1.0, dt=1.0, A=None, C=None, tau=1.0, ethermo=0.0, s=None):
        super(ThermoNMGLEG, self).__init__(temp, dt, A, C, ethermo, s)
        self.tau_ = depend_value(value=tau, name="tau")

    def bind(
        self,
        beads=None,
        atoms=None,
        pm=None,
        nm=None,
        prng=None,
        fixdof=None,
        fixcom=None,
    ):
        """Binds the appropriate degrees of freedom to the thermostat.

        This takes an object with degrees of freedom, and makes their momentum
        and mass vectors members of the thermostat. It also then creates the
        objects that will hold the data needed in the thermostat algorithms
        and the dependency network. Actually, this specific thermostat requires
        being called on a beads object.

        Args:
           nm: An optional normal modes object to take the mass and momentum
              vectors from.
           prng: An optional pseudo random number generator object. Defaults to
              Random().
           fixdof: An optional integer which can specify the number of constraints
              applied to the system. Defaults to zero.
           fixcom: An optional boolean which tells whether the COM is fixed.
        """

        super(ThermoNMGLEG, self).bind(nm=nm, prng=prng, fixdof=fixdof, fixcom=fixcom)

        # global thermostat on the centroid
        self._svr = ThermoSVR(self.temp, self.dt, self.tau)
        self._svr.bind(pm=(nm.pnm_[0, :], nm.dynm3_[0, :]), prng=self.prng)
        dpipe(self.temp_, self._svr.temp_)
        dpipe(self.dt_, self._svr.dt_)
        dpipe(self.tau_, self._svr.tau_)
        # which adds the energy it exchanges to that of this thermostat
        self._svr.ethermo_ = self.ethermo_

    def step(self):
        """Applies the GLEs of the normal modes, then the SVR thermostat of the
        centroid."""

        super(ThermoNMGLEG, self).step()
        self._svr.step()


dproperties(ThermoNMGLEG, ["tau"])


class ThermoCL(Thermostat):
    """Represents a Langevin thermostat for systems driven by forces which are statistical
       in nature, i.e. they contain noise, and/or have an unwanted dissipative effect.
       This thermostat's dissipative term is modified to compensate for the inherent noise.
       Similarly, the noise term is modified to compensate for the inherent dissipation.
       The time scales of inherent diffusion and drift (intau and idtau) must be set
       to adequate values in order to make the system reach the target temperature.
       Alternatively, if the automatic parameter adjustment time scale apat is set > 0
       and either intau OR idtau are initially set to a value > 0, the respective parameter
       will be automatically adjusted over time, driven by current versus target temperature.

       Author: Jan Kessler <jakessle@t-online.de>

    Depend objects:
       tau: Thermostat damping time scale. Larger values give a less strongly
          coupled thermostat.
       intau: Inherent noise time scale. Smaller intau results in more compensating drift.
       idtau: Inherent dissipation time scale. Smaller idtau results in more compensating diffusion.
       apat: Automatic parameter adjustment time scale.
       lgT: Langevin coefficient of drift.
       inT: Coefficient of drift compensating for inherent noise.
       idT: Coefficient of drift of inherent dissipation.
       T: Coefficient of the drift contribution of the thermostat, i.e. the
          dissipation back towards equilibrium. Depends on lgT and inT.
       S: Coefficient of the diffusive contribution of the thermostat, i.e.
          the uncorrelated Gaussian noise. Depends on lgT, idT and the temperature.
    """

    def get_lgT(self):
        """Calculates the Langevin coefficient of drift."""

        if self.tau > 0:
            return np.exp(-0.5 * self.dt / self.tau)
        else:
            return 1.0

    def get_inT(self):
        """Calculates the coefficient of drift to compensate for the inherent noise."""

        if self.intau > 0:
            return np.exp(-0.5 * self.dt / self.intau)
        else:
            return 1.0

    def get_idT(self):
        """Calculates the coefficient of drift for the inherent dissipation."""

        if self.idtau > 0:
            return np.exp(-0.5 * self.dt / self.idtau)
        else:
            return 1.0

    def get_T(self):
        """Calculates the coefficient of the thermosta'st drift of the velocities."""

        return self.lgT * self.inT

    def get_S(self):
        """Calculates the coefficient of the white noise."""

        return np.sqrt(Constants.kb * self.temp * (1.0 - (self.lgT * self.idT) ** 2))

    def __init__(self, temp=1.0, dt=1.0, tau=0, intau=0, idtau=0, apat=0, ethermo=0.0):
        """Initialises ThermoCL.

        Args:
           temp: The simulation temperature. Defaults to 1.0.
           dt: The simulation time step. Defaults to 1.0.
           tau: The thermostat damping timescale. Defaults to 0 (off).
           intau: Estimated inherent noise time coefficient. Defaults to 0 (off).
           idtau: Estimated inherent dissipation time coefficient. Defaults to 0 (off).
           apat: Automatic parameter adjustment time scale. Defaults to 0 (off).
           ethermo: The initial heat energy transferred to the bath.
              Defaults to 0.0. Will be non-zero if the thermostat is
              initialised from a checkpoint file.
        """

        super(ThermoCL, self).__init__(temp, dt, ethermo)

        self.idstep = False
        self.tau_ = depend_value(value=tau, name="tau")
        self.intau_ = depend_value(value=intau, name="intau")
        self.idtau_ = depend_value(value=idtau, name="idtau")
        self.apat_ = depend_value(value=apat, name="apat")
        self.lgT_ = depend_value(
            name="lgT", func=self.get_lgT, dependencies=[self.tau_, self.dt_]
        )
        self.inT_ = depend_value(
            name="inT", func=self.get_inT, dependencies=[self.intau_, self.dt_]
        )
        self.idT_ = depend_value(
            name="idT", func=self.get_idT, dependencies=[self.idtau_, self.dt_]
        )
        self.T_ = depend_value(
            name="T", func=self.get_T, dependencies=[self.lgT_, self.inT_]
        )
        self.S_ = depend_value(
            name="S", func=self.get_S, dependencies=[self.temp_, self.lgT_, self.idT_]
        )

    def step(self):
        """Updates the bound momentum vector with a langevin thermostat."""

        et = self.ethermo
        p = xp.asarray(self.p, copy=True)
        sm = self.sm

        p /= sm

        et += (p @ p) * 0.5
        p *= self.T
        p += self.S * self.prng.gvec(len(p))
        et -= (p @ p) * 0.5

        p *= sm

        self.p = p
        self.ethermo = et

        if self.apat > 0 and self.idstep and ((self.intau != 0) ^ (self.idtau != 0)):
            ekin = float(self.p @ (self.p / self.m)) * 0.5
            mytemp = ekin / Constants.kb / self.ndof * 2

            if self.intau != 0:
                if mytemp != 0:
                    self.intau /= (mytemp / self.temp) ** (self.dt / self.apat)
                print(("ThermoCL inherent noise time scale: " + str(self.intau)))
            else:
                self.idtau *= (mytemp / self.temp) ** (self.dt / self.apat)
                print(("ThermoCL inherent dissipation time scale: " + str(self.idtau)))

        self.idstep = not self.idstep


dproperties(ThermoCL, ["tau", "T", "S", "idtau", "intau", "apat", "lgT", "inT", "idT"])


class ThermoFFL(ThermoLangevin):
    """Represents a fast-forward langevin thermostat.

    Depend objects:
       tau: Thermostat damping time scale. Larger values give a less strongly
          coupled thermostat.
       T: Coefficient of the diffusive contribution of the thermostat, i.e. the
          drift back towards equilibrium. Depends on tau and the time step.
       S: Coefficient of the stochastic contribution of the thermostat, i.e.
          the uncorrelated Gaussian noise. Depends on T and the temperature.
       flip: Type of flip to use ('soft', 'hard', 'rescale').
    """

    def __init__(self, temp=1.0, dt=1.0, tau=1.0, ethermo=0.0, flip="rescale"):
        """Initialises ThermoFFL.

        Args:
           temp: The simulation temperature. Defaults to 1.0.
           dt: The simulation time step. Defaults to 1.0.
           tau: The thermostat damping timescale. Defaults to 1.0.
           ethermo: The initial heat energy transferred to the bath.
              Defaults to 0.0. Will be non-zero if the thermostat is
              initialised from a checkpoint file.
           flip: The flipping type. Defaults to 'rescale'.
              Allowed values are 'soft', 'hard', 'rescale', 'none'.
        """

        super(ThermoFFL, self).__init__(temp=temp, dt=dt, tau=tau, ethermo=ethermo)

        self.flip_ = depend_value(value=flip, name="flip")

        allowed_flips = ["soft", "hard", "rescale", "none"]
        if not (self.flip in allowed_flips):
            raise KeyError(
                "Invalid flip type "
                + self.flip
                + '; allowed flip types: "'
                + '", "'.join(allowed_flips)
                + '"'
            )

    def step(self):
        """Updates the bound momentum vector with a fast-forward langevin thermostat."""

        et = self.ethermo
        p = xp.asarray(self.p, copy=True)
        sm = self.sm

        p /= sm

        # Store momentum before langevin step
        p_old = xp.asarray(p, copy=True)

        # Accumulate conserved quantity
        et += (p @ p) * 0.5

        # Do standard langevin thermostatting
        p *= self.T
        p += self.S * self.prng.gvec(len(p))

        # Check whether to flip momenta back
        if self.flip == "soft":
            # Soft flip
            p_old = xp.reshape(p_old, (-1, 3))
            p_new = xp.reshape(p, (-1, 3))
            dotpr = hfunc(xp.sum(p_old * p_new, axis=1) / xp.sum(p_old * p_old, axis=1))
            p += xp.reshape(dotpr[:, None] * p_old, (-1,))
        elif self.flip == "hard":
            # Hard flip
            p = p * xp.sign(p * p_old)
        elif self.flip == "rescale":
            # Rescale flip
            p_old = xp.reshape(p_old, (-1, 3))
            p_new = xp.reshape(p, (-1, 3))
            scalfac = xp.linalg.vector_norm(p_new, axis=1) / xp.linalg.vector_norm(
                p_old, axis=1
            )
            p = xp.reshape(scalfac[:, None] * p_old, (-1,))
        # Otherwise we have chosen 'none', and we just don't do anything here

        # Accumulate conserved quantity
        et -= (p @ p) * 0.5

        p *= sm

        self.p = p
        self.ethermo = et


dproperties(ThermoFFL, ["flip"])


class MultiThermo(Thermostat):
    def __init__(self, temp=1.0, dt=1.0, ethermo=0.0, thermolist=None):
        """Initialises Thermostat.

        Args:
           temp: The simulation temperature. Defaults to 1.0.
           dt: The simulation time step. Defaults to 1.0.
           ethermo: The initial heat energy transferred to the bath.
              Defaults to 0.0. Will be non-zero if the thermostat is
              initialised from a checkpoint file.
        """

        self.tlist = thermolist
        self.temp_ = depend_value(name="temp", value=temp)
        self.dt_ = depend_value(name="dt", value=dt)
        self.ethermo_ = depend_value(name="ethermo", value=ethermo)
        for t in self.tlist:
            dpipe(self.dt_, t.dt_)
            dpipe(self.temp_, t.temp_)

    def get_ethermo(self):
        et = 0.0
        for t in self.tlist:
            et += t.ethermo
        return et

    def bind(
        self,
        beads=None,
        atoms=None,
        pm=None,
        nm=None,
        prng=None,
        fixdof=None,
        fixcom=None,
    ):
        """Binds the appropriate degrees of freedom to the thermostat."""

        # just binds all the sub-thermostats
        for t in self.tlist:
            t.bind(beads=beads, atoms=atoms, pm=pm, nm=nm, prng=prng, fixdof=fixdof)
        dsetfunc(self.ethermo_, self.get_ethermo, [t.ethermo_ for t in self.tlist])

    def step(self):
        """Steps through all sub-thermostats."""

        for t in self.tlist:
            t.step()
        pass


def hfunc(x):
    return (xp.sign(x) - 1.0) * x
