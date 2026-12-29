"""Contains the classes that deal with the normal mode representation.

Deals with the normal mode transformation, including the complications
introduced by PA-CMD when the bead masses are rescaled. Also deals with
the change in the dynamics introduced by this mass-scaling, and has its
own functions to calculate the kinetic energy, and the exact propagator
in the normal mode representation under the ring polymer Hamiltonian.
"""

# This file is part of i-PI.
# i-PI Copyright (C) 2014-2015 i-PI developers
# See the "licenses" directory for full license information.


import numpy as np

from ipi.utils.depend import *
from ipi.utils import units
from ipi.utils import nmtransform
from ipi.utils.eco import eco_o_eva
from ipi.utils.array_backend import xp, xp_setitem, to_numpy
from ipi.utils.jit import compiled
from ipi.utils.messages import verbosity, warning, info
from ipi.utils.exchange import *

__all__ = ["NormalModes"]

# the modes whose dynamical mass factors are computed from the frequencies of
# the free ring polymer, and so change with the temperature. The factors of the
# other modes (rpmd, eco) are all ones
SCALED_MASS_MODES = ("manual", "pa-cmd", "wmax-cmd")


@compiled
def _free_rp_step(pnm, qnm, prop_pq_ms):
    """Returns the momenta and positions of the normal modes other than the
    centroid after a step of the free ring polymer, given those of all the
    modes and the propagator combined with the masses."""

    p, q, prop = pnm[1:], qnm[1:], prop_pq_ms[:, :, 1:]
    return p * prop[0, 0] + q * prop[0, 1], p * prop[1, 0] + q * prop[1, 1]


@compiled
def _free_gauge_step(pnm, qnm, prop_pq_ms, prop_gauge, m3):
    """As `_free_rp_step`, with a gauge field that couples each normal mode k
    to its partner nbeads-k through the propagator `prop_gauge`."""

    p, q, m, prop = pnm[1:], qnm[1:], m3[1:], prop_pq_ms[:, :, 1:]
    # without the centroid, the partners are the modes in reverse order
    pp, qp = xp.flip(p, axis=0), xp.flip(q, axis=0)
    cross = prop_gauge[..., None]
    new_p = p * prop[0, 0] + q * prop[0, 1]
    new_q = p * prop[1, 0] + q * prop[1, 1]
    return (
        new_p + pp * cross[0, 0] + qp * cross[0, 1] * m,
        new_q + pp * cross[1, 0] / m + qp * cross[1, 1],
    )


class NormalModes:
    """Handles the path normal modes.

    Normal-modes transformation, determination of path frequencies,
    dynamical mass matrix change, etc.

    Attributes:
       natoms: The number of atoms.
       nbeads: The number of beads.
       beads: The beads object for which the normal mode transformation should
          be done.
       ensemble: The ensemble object, specifying the temperature to hold the
          system to.
       motion: The motion object that will need normal-mode transformation and propagator
       transform: A nm_trans object that contains the functions that are
          required for the normal mode transformation.


    Depend objects:
       mode: A string specifying how the bead masses are chosen.
       transform_method: A string specifying how to do the normal mode
          transformation.
       nm_freqs: An array that specifies how the normal mode frequencies
          of the ring polymers are to be calculated, and thus how the
          bead masses should be chosen.
       qnm: The bead positions in the normal mode representation. Depends on
          beads.q.
       pnm: The bead momenta in the normal mode representation. Depends on
          beads.p.
       omegan: The effective vibrational frequency for the interaction
          between the replicas. Depends on the simulation temperature.
       omegan2: omegan**2.
       omegak: The normal mode frequencies for the free ring polymer.
          Trotter values, or economised ("eco") values fitted to reproduce
          harmonic radii of gyration. Depends on omegan, mode and nm_freqs.
       gauge_mode: A string specifying how the gauge fields are given.
       gauge: The strengths of the gauge fields given in input (angular
          frequencies). Empty, or all zeros, without fields.
       gammak: The gauge field on each normal mode, of opposite signs for the
          two modes of a pair (see _gauge_matrices for the equations of motion).
          Depends on gauge, gauge_mode, mode and propagator.
       prop_pq: An array holding the exact normal mode propagator for the
          free ring polymer, using mass scaled coordinates.
          See J. Chem. Phys. 133, 124101 (2010). Depends on the bead masses,
          the timestep and gammak.
       prop_gauge: The part of the propagator that couples the two modes of
          each pair in a gauge field, for the modes other than the centroid.
          Depends on omegak, gammak, propagator and the timestep.
       nm_factor: An array of dynamical mass factors associated with each of
          the normal modes. Depends on nm_freqs and mode, and on omegak (so on
          the temperature) for the manual, pa-cmd and wmax-cmd modes with
          more than one bead: the factors of the other paths are all ones.
       dynm3: An array that gives the dynamical masses of individual atoms in the
          normal modes representation. Depends on nm_factor and beads.m3.
       dynomegak: The scaled vibrational frequencies. Depends on nm_factor and
          omegak.
       kins: A list of the kinetic energy for each normal mode, as
          calculated in the normal mode representation, using the
          dynamical mass factors. Depends on beads.sm3, beads.p and nm_factor.
       kin: The total kinetic energy, as calculated in the normal mode
          representation, using the dynamical mass factors.
       kstress: The kinetic stress tensor, as calculated in the normal mode
          representation, using the dynamical mass factors. Depends on
          beads.sm3, beads.p and nm_factor.
    """

    def __init__(
        self,
        mode="rpmd",
        transform_method="matrix",
        propagator="exact",
        freqs=None,
        open_paths=None,
        bosons=None,
        dt=1.0,
        nmts=1,
        fft_threads=1,
        fft_float32=False,
        gauge_mode="uniform",
        gauge=None,
    ):
        """Initializes NormalModes.

        Sets the options for the normal mode transform.

        Args:
           mode: A string specifying how to calculate the bead masses.
           transform_method: A string specifying how to do the normal mode
              transformation.
           freqs: A list of data used to calculate the dynamical mass factors.
           gauge_mode: A string specifying how the gauge fields are given:
              'uniform' or 'manual' (see get_gammak).
           gauge: A list of the strengths of the gauge fields.
        """

        if freqs is None:
            freqs = []
        if gauge is None:
            gauge = []
        if open_paths is None:
            open_paths = []
        self.open_paths = np.asarray(open_paths, int)
        if bosons is None:
            bosons = np.zeros(0, int)
        self.bosons_ = depend_value(name="bosons", value=bosons)
        self.nmts_ = depend_value(name="nmts", value=nmts)
        self.dt_ = depend_value(name="dt", value=dt)
        self.mode_ = depend_value(name="mode", value=mode)
        self.transform_method_ = depend_value(
            name="transform_method", value=transform_method
        )
        self.propagator_ = depend_value(name="propagator", value=propagator)
        self.nm_freqs_ = depend_array(
            name="nm_freqs", value=np.asarray(freqs, float), host=True
        )
        self.fft_threads = fft_threads
        self.fft_float32 = fft_float32
        self.gauge_mode_ = depend_value(name="gauge_mode", value=gauge_mode)
        self.gauge_ = depend_array(
            name="gauge", value=np.asarray(gauge, float), host=True
        )

    def copy(self, freqs=None):
        """Creates a new NormalModes object from the original.

        Returns:
           A NormalModes object with the same arrays as the original.
        """

        if freqs is None:
            freqs = self.nm_freqs.copy()

        newnm = NormalModes(
            self.mode,
            self.transform_method,
            self.propagator,
            freqs,
            self.open_paths,
            self.bosons,
            self.dt,
            self.nmts,
            self.fft_threads,
            self.fft_float32,
            self.gauge_mode,
            self.gauge.copy(),
        )
        return newnm

    def bind(self, ensemble, motion, beads=None, forces=None):
        """Initializes the normal modes object and binds to beads and ensemble.

        Do all the work down here as we need a full-formed necklace and ensemble
        to know how this should be done.

        Args:
           beads: A beads object to be bound.
           ensemble: An ensemble object to be bound.
        """

        self.ensemble = ensemble
        self.motion = motion
        if beads is None:
            self.beads = motion.beads
        else:
            self.beads = beads

        self.forces = forces
        self.nbeads = beads.nbeads
        self.natoms = beads.natoms

        self.bosons = self.resolve_bosons()
        # indices of the coordinates of the atoms with open paths
        self.open_paths_coords = nmtransform.open_columns(self.open_paths)

        # eco springs are only defined for distinguishable particles
        if self.mode == "eco":
            if len(self.bosons) > 0:
                raise ValueError("ECO mode cannot be used with bosons.")
            if len(self.nm_freqs) != 1:
                raise ValueError(
                    "ECO mode requires one frequency, the maximum physical frequency to be reproduced."
                )

        # sets up what's necessary to perform nm transformation.
        if self.nbeads == 1:  # classical trajectory! don't waste time doing anything!
            self.transform = nmtransform.nm_noop(nbeads=self.nbeads)
        elif self.transform_method == "fft":
            self.transform = nmtransform.nm_fft(
                nbeads=self.nbeads,
                natoms=self.natoms,
                open_paths=self.open_paths,
                n_threads=self.fft_threads,
                single_precision=self.fft_float32,
            )
        elif self.transform_method == "matrix":
            self.transform = nmtransform.nm_trans(
                nbeads=self.nbeads, open_paths=self.open_paths
            )

        # normal-mode representation of the path, synchronized with the bead
        # representation, which holds the initial positions and momenta
        self.qnm_ = depend_array(
            name="qnm", value=np.zeros((self.nbeads, 3 * self.natoms), float)
        )
        self.pnm_ = depend_array(
            name="pnm", value=np.zeros((self.nbeads, 3 * self.natoms), float)
        )
        dsynchro(
            self.beads.q_,
            self.qnm_,
            lambda: self.transform.nm2b(self.qnm),
            lambda: self.transform.b2nm(self.beads.q),
        )
        dsynchro(
            self.beads.p_,
            self.pnm_,
            lambda: self.transform.nm2b(self.pnm),
            lambda: self.transform.b2nm(self.beads.p),
        )

        # forces can be converted in nm representation, but here it makes no sense to set up a sync mechanism,
        # as they always get computed in the bead rep
        if self.forces is not None:
            self.fnm_ = depend_array(
                name="fnm",
                value=np.zeros((self.nbeads, 3 * self.natoms), float),
                func=(lambda: self.transform.b2nm(self.forces.f)),
                dependencies=[self.forces.f_],
            )
        else:  # have a fall-back plan when we don't want to initialize a force mechanism, e.g. for ring-polymer initialization

            def no_forces():
                raise ValueError(
                    "Cannot access NM forces when initializing the NM object without providing a force reference!"
                )

            self.fnm_ = depend_array(
                name="fnm",
                value=np.zeros((self.nbeads, 3 * self.natoms), float),
                func=no_forces,
                dependencies=[],
            )

        # create path-frequencies related properties
        self.omegan_ = depend_value(
            name="omegan", func=self.get_omegan, dependencies=[self.ensemble.temp_]
        )
        self.omegan2_ = depend_value(
            name="omegan2", func=self.get_omegan2, dependencies=[self.omegan_]
        )
        self.omegak_ = depend_array(
            name="omegak",
            value=np.zeros(self.beads.nbeads, float),
            func=self.get_omegak,
            dependencies=[self.omegan_, self.nm_freqs_, self.mode_],
        )
        self.omegak2_ = depend_array(
            name="omegak2",
            value=np.zeros(self.beads.nbeads, float),
            func=(lambda: self.omegak**2),
            dependencies=[self.omegak_],
        )

        # Add o_omegak to calculate the freq in the case of open path
        self.o_omegak_ = depend_array(
            name="o_omegak",
            value=np.zeros(self.beads.nbeads, float),
            func=self.get_o_omegak,
            dependencies=[self.omegan_, self.nm_freqs_, self.mode_],
        )

        # sets up "dynamical" masses -- mass-scalings to give the correct RPMD/CMD dynamics.
        # Only the factors of the scaled-mass modes follow the frequencies of
        # the free ring polymer, and so the temperature. The others are all
        # ones, and do not depend on the frequencies, so that a change of
        # temperature (e.g. a swap of temperatures in replica exchange) does not
        # recompute the dynamical masses, the kinetic energies and stresses,
        # and what depends on them.
        self._scaled_masses = self.has_scaled_masses()
        self.nm_factor_ = depend_array(
            name="nm_factor",
            value=np.zeros(self.nbeads, float),
            func=self.get_nmm,
            dependencies=([self.omegak_] if self._scaled_masses else [])
            + [self.nm_freqs_, self.mode_],
        )
        # add o_nm_factor for the dynamical mass in the case of open paths
        self.o_nm_factor_ = depend_array(
            name="o_nm_factor",
            value=np.zeros(self.nbeads, float),
            func=self.get_o_nmm,
            dependencies=([self.o_omegak_] if self._scaled_masses else [])
            + [self.nm_freqs_, self.mode_],
        )
        self.dynm3_ = depend_array(
            name="dynm3",
            value=np.zeros((self.nbeads, 3 * self.natoms), float),
            func=self.get_dynm3,
            dependencies=[self.nm_factor_, self.o_nm_factor_, self.beads.m3_],
        )
        self.dynomegak_ = depend_array(
            name="dynomegak",
            value=np.zeros(self.nbeads, float),
            func=self.get_dynwk,
            dependencies=[self.nm_factor_, self.omegak_],
        )

        dpipe(self.motion.dt_, self.dt_)

        self.gammak_ = depend_array(
            name="gammak",
            value=np.zeros(self.nbeads, float),
            func=self.get_gammak,
            dependencies=[
                self.gauge_,
                self.gauge_mode_,
                self.mode_,
                self.propagator_,
            ],
        )
        self.gammak_.get()  # checks the input

        self.prop_pq_ = depend_array(
            name="prop_pq",
            value=np.zeros((2, 2, self.beads.nbeads)),
            func=self.get_prop_pq,
            dependencies=[
                self.omegak_,
                self.nm_factor_,
                self.dt_,
                self.propagator_,
                self.gauge_,
                self.gammak_,
            ],
        )
        self.prop_gauge_ = depend_array(
            name="prop_gauge",
            value=np.zeros((2, 2, self.beads.nbeads - 1)),
            func=self.get_prop_gauge,
            dependencies=[self.omegak_, self.gammak_, self.dt_, self.propagator_],
        )

        self.o_prop_pq_ = depend_array(
            name="o_prop_pq",
            value=np.zeros((2, 2, self.beads.nbeads)),
            func=self.get_o_prop_pq,
            dependencies=[
                self.o_omegak_,
                self.o_nm_factor_,
                self.dt_,
                self.propagator_,
            ],
        )

        # mass-scaled propagator of all the paths, closed and open
        self.prop_pq_ms_ = depend_array(
            name="prop_pq_ms",
            value=np.zeros((2, 2, self.beads.nbeads, 3 * self.beads.natoms)),
            func=self.get_prop_pq_ms,
            dependencies=[self.prop_pq_, self.o_prop_pq_, self.beads.m3_],
        )

        # if the mass matrix is not the RPMD one, the MD kinetic energy can't be
        # obtained in the bead representation because the masses are all mixed up
        self.kins_ = depend_array(
            name="kins",
            value=np.zeros(self.nbeads, float),
            func=self.get_kins,
            dependencies=[self.pnm_, self.dynm3_],
        )
        self.kin_ = depend_value(
            name="kin", func=self.get_kin, dependencies=[self.kins_]
        )
        self.kstress_ = depend_array(
            name="kstress",
            value=np.zeros((3, 3), float),
            func=self.get_kstress,
            dependencies=[self.pnm_, self.dynm3_],
        )

        spring_dependencies = [
            self.qnm_,
            self.omegak_,
            self.o_omegak_,
            self.beads.m3_,
            self.beads.q_,
        ]
        if len(self.bosons) > 0:
            self.exchange_potential = ExchangePotential(self.nbeads, len(self.bosons))
            self.exchange_potential.bind(self.beads, self.ensemble, self)
            spring_dependencies.append(self.exchange_potential.vspring_and_fspring_)
        else:
            self.exchange_potential = None

        # the spring energy and forces are computed separately, as the energy is
        # read at every step and the forces only by some propagators
        self.vspring_ = depend_value(
            name="vspring",
            value=0.0,
            func=self.get_vspring,
            dependencies=spring_dependencies,
        )
        self.fspring_ = depend_array(
            name="fspring",
            value=np.zeros((self.nbeads, 3 * self.natoms), float),
            func=self.get_fspring,
            dependencies=list(spring_dependencies),
        )

        if self.propagator == "cayley" and not bool(
            xp.all(self.dynm3 == self.beads.m3)
        ):
            warning(
                "Cayley propagation has not been tested with dynamical masses "
                "different from the physical masses."
            )

    def resolve_bosons(self):
        if not isinstance(self.bosons, tuple):
            return self.bosons

        bosons_lst, id_mode = self.bosons
        if id_mode == "index":
            bosons_array = bosons_lst.astype(int)
        elif id_mode == "label":
            for latom in bosons_lst:
                if latom not in set(self.beads.names):
                    raise ValueError("Unknown atom label %s for boson" % latom)
            bosons_array = np.asarray(
                [
                    i
                    for i in range(self.beads.natoms)
                    if (self.beads.names[i] in bosons_lst)
                ]
            )
        else:
            raise ValueError(
                "Error resolving boson identifies using unknown method %s" % id_mode
            )

        if len(bosons_array) > 0 and (
            np.min(bosons_array) < 0 or np.max(bosons_array) >= self.beads.natoms
        ):
            raise ValueError("Invalid index for boson, got %s" % str(bosons_array))

        return bosons_array

    def get_omegan(self):
        """Returns the effective vibrational frequency for the interaction
        between replicas.
        """

        return (
            self.ensemble.temp * self.nbeads * units.Constants.kb / units.Constants.hbar
        )

    def get_omegan2(self):
        """Returns omegan**2."""

        return self.omegan**2

    def get_omegak(self):
        """Gets the normal mode frequencies.

        Returns:
           A list of the normal mode frequencies for the free ring polymer.
           The first element is the centroid frequency (0.0).
           For mode="eco", returns economised frequencies optimized to
           reproduce the radii of gyration of harmonic oscillators with
           frequencies up to nm_freqs[0].
        """

        if self.mode == "eco":
            if len(self.nm_freqs) != 1:
                raise ValueError(
                    "ECO mode requires one frequency, the maximum physical frequency to be reproduced."
                )
            # xmax = beta*hbar*omega_max, given that omegan = nbeads/(beta*hbar)
            xmax = self.nm_freqs[0] * self.nbeads / self.omegan
            # seeds the fit with the previous solution (the stale value held in
            # the depend array), which speeds up re-fits when temperature changes
            y0 = (
                to_numpy(self.omegak_._load()[1 : self.nbeads // 2 + 1])
                * self.nbeads
                / self.omegan
            )
            if not np.all(y0 > 0):  # zeros before the first evaluation
                y0 = None
            return xp.asarray(self.omegan * nmtransform.eco_eva(self.nbeads, xmax, y0))
        return xp.asarray(self.omegan * nmtransform.nm_eva(self.nbeads))

    def get_o_omegak(self):
        """Gets the normal mode frequencies for an open path.

        Returns:
           A list of the normal mode frequencies for the free polymer.
           The first element is the centroid frequency (0.0).
           For mode="eco", returns the economised open-chain frequencies,
           fitted to the radii of gyration and end-to-end variances of
           harmonic oscillators with frequencies up to nm_freqs[0].
        """

        if self.mode == "eco" and len(self.open_paths) > 0:
            xmax = self.nm_freqs[0] * self.nbeads / self.omegan
            return xp.asarray(self.omegan * eco_o_eva(self.nbeads, xmax))
        return xp.asarray(self.omegan * nmtransform.o_nm_eva(self.nbeads))

    def get_dynwk(self):
        """Gets the dynamical normal mode frequencies.

        Returns:
           A list of the scaled normal mode frequencies for the free ring polymer.
           The first element is the centroid frequency (0.0).
        """

        return self.omegak / xp.sqrt(self.nm_factor)

    def get_prop_pq(self):
        """Gets the exact or Cayley-transformed normal mode propagator matrix.
        The latter allows for longer timestep (nve) and more efficient sampling (nvt).


        Note the special treatment for the centroid normal mode, which is
        propagated using the standard velocity Verlet algorithm as required.
        Note that both the normal mode positions and momenta are propagated
        using this matrix.

        Returns:
           An array of the form (2, 2, nbeads). Each 2*2 array prop_pq[:,:,i]
           gives the exact propagator or Cayley propagator for the i-th normal mode of the
           ring polymer. In a gauge field, it is the part that acts on the
           mode itself (see prop_gauge for the part that acts on its partner).
        """

        prop = self._propagator_matrices(self.omegak, self.nm_factor)
        if self.has_gauge():
            prop = xp.concat([prop[:, :, :1], self._gauge_matrices()[0]], axis=-1)
        return prop

    def get_prop_gauge(self):
        """Returns the part of the propagator in a gauge field that acts on the
        partner of each normal mode, as an array of shape (2, 2, nbeads-1),
        without the centroid."""

        return self._gauge_matrices()[1]

    def _gauge_matrices(self):
        """Exact or Cayley propagators of the pairs of normal modes in a gauge field.

        A mode of frequency w and its partner (primed) follow, for physical
        masses m and a field g (of opposite sign for the partner),

           dq/dt = p / m,   dp/dt = -m w^2 q + 2 g p'.

        In axes that rotate with angular frequency g in the plane of the two
        modes, this is a harmonic motion of frequency s = sqrt(w^2 + g^2). In
        fixed axes, it is the sum of two motions of frequencies s + g and s - g.

        The integrators make two of these steps between the kicks of the forces.
        If a motion makes about half a turn between kicks, they add up and the
        energy grows. With the exact propagator, which advances a motion of
        frequency f by f dt, strong fields need a short time step to avoid it.

        The Cayley propagator advances it by arctan(f dt). Two steps are then the
        Cayley transform (1 - A dt)^-1 (1 + A dt) of the motion between kicks,
        where A is the matrix of the equations above, and make always less than
        half a turn. Each step is thus the square root of a Cayley transform, as in
        Korol et al., J. Chem. Phys. 152, 104102 (2020), and not a Cayley transform
        as without fields (see _propagator_matrices): two of those can make more
        than half a turn, and the energy drifts with strong fields.

        Returns:
           Two arrays of shape (2, 2, nbeads-1), for the modes other than the
           centroid, that propagate each mode from its own momentum and position,
           and from those of its partner."""

        dt, w, g = self.dt, self.omegak[1:], self.gammak[1:]
        s = xp.sqrt(w**2 + g**2)
        phase, turn = s * dt, g * dt
        if self.propagator == "cayley":
            # the square root of the Cayley transform of the motion over 2 dt
            fast, slow = xp.arctan((s + g) * dt), xp.arctan((s - g) * dt)
            phase, turn = (fast + slow) / 2, (fast - slow) / 2
        # harmonic motion in the rotating axes, and rotation of the axes. The
        # terms with g * sin come from the velocity of the rotation
        cos, sin = xp.cos(phase), xp.sin(phase) / s
        c, r = xp.cos(turn), xp.sin(turn)
        own = [
            [c * cos - r * g * sin, -(w**2) * c * sin],
            [c * sin, c * cos + r * g * sin],
        ]
        partner = [
            [r * cos + c * g * sin, -(w**2) * r * sin],
            [r * sin, r * cos - c * g * sin],
        ]
        return tuple(xp.stack([xp.stack(row) for row in m]) for m in (own, partner))

    def _propagator_matrices(self, omegak, nm_factor):
        """Exact or Cayley propagators for normal modes with frequencies
        `omegak` and dynamical mass factors `nm_factor`, as an array of shape
        (2, 2, nbeads). The centroid is propagated with velocity Verlet."""

        dt = self.dt
        # Note that the propagator uses mass-scaled momenta.
        sk = xp.sqrt(nm_factor[1:])
        wk = omegak[1:]
        if self.propagator == "cayley":
            square = (wk * dt / 2) ** 2
            diag = (1 - square) / (1 + square)
            p_from_q = -(4 * square / dt * sk) / (1 + square)
            q_from_p = dt / sk / (1 + square)
        else:  # exact propagator
            dtomegak = wk * dt / sk
            diag = xp.cos(dtomegak)
            p_from_q = -xp.sin(dtomegak) * wk * sk
            q_from_p = xp.sin(dtomegak) / (wk * sk)
        pqk = xp.stack([xp.stack([diag, p_from_q]), xp.stack([q_from_p, diag])])
        centroid = xp.asarray([[[1.0], [0.0]], [[dt], [1.0]]])
        return xp.concat([centroid, pqk], axis=-1)

    def get_prop_pq_ms(self):
        """Combines the propagator with the atom masses to make a single array
        that can be multiplied to propagate the normal modes dynamics. The
        atoms with open paths have the propagator of the open paths."""

        m3 = self.beads.m3
        pq = self.prop_pq[..., None] * xp.ones_like(m3)
        if len(self.open_paths) > 0:
            opc = self.open_paths_coords
            pq = xp_setitem(pq, (..., opc), self.o_prop_pq[..., None])
        # the p-from-q terms are multiplied by the masses, the q-from-p ones divided
        return xp.stack(
            [xp.stack([pq[0, 0], pq[0, 1] * m3]), xp.stack([pq[1, 0] / m3, pq[1, 1]])]
        )

    def get_o_prop_pq(self):
        """Gets the normal mode propagator matrix for the open case.

        Note the special treatment for the centroid normal mode, which is
        propagated using the standard velocity Verlet algorithm as required.
        Note that both the normal mode positions and momenta are propagated
        using this matrix.

        Returns:
           An array of the form (2, 2, nbeads). Each 2*2 array o_prop_pq[:,:,i]
           gives the exact propagator for the i-th normal mode of the
           ring polymer.
        """

        return self._propagator_matrices(self.o_omegak, self.o_nm_factor)

    def has_gauge(self):
        """Returns True if there are gauge fields on the normal modes, which
        come in pairs only with three or more beads."""

        return self.nbeads > 2 and bool(np.any(self.gauge))

    def get_gammak(self):
        """Returns the gauge field on each normal mode, and checks that the
        fields given in input can be used.

        Modes k and nbeads-k, for 1 <= k < nbeads/2, are a pair, with fields
        Gamma_k and -Gamma_k. The centroid and, for an even number of beads, the
        mode nbeads/2 have no partner and no field. Gamma_k is k * gauge[0]
        with the 'uniform' mode, and gauge[k-1] with the 'manual' one.
        """

        gammak = np.zeros(self.nbeads, float)
        if not self.has_gauge():
            if np.any(self.gauge):
                warning(
                    "Gauge fields have no effect with fewer than three beads.",
                    verbosity.low,
                )
            return xp.asarray(gammak)

        npairs = (self.nbeads - 1) // 2
        if self.gauge_mode == "uniform":
            if len(self.gauge) != 1:
                raise ValueError(
                    "A uniform gauge field requires a single value "
                    "(style='manual' takes one for each pair)."
                )
            fields = self.gauge[0] * np.arange(1, npairs + 1)
        else:
            if len(self.gauge) != npairs:
                raise ValueError(
                    f"Manual gauge fields require {npairs} values with {self.nbeads} "
                    "beads, one for each pair of internal modes of the path."
                )
            fields = self.gauge
        if self.mode != "rpmd":
            raise ValueError(
                "Gauge fields require physical masses and Trotter springs, "
                f"and cannot be used with the '{self.mode}' frequencies."
            )
        if self.propagator == "bab":
            raise ValueError("Gauge fields require the exact or the Cayley propagator.")
        if len(self.open_paths) > 0 or len(self.bosons) > 0:
            raise ValueError("Gauge fields cannot be used with open paths or bosons.")

        gammak[1 : npairs + 1] = fields
        gammak[self.nbeads - npairs :] = -fields[::-1]
        return xp.asarray(gammak)

    def get_nmm(self):
        """Returns dynamical mass factors, i.e. the scaling of normal mode
        masses that determine the path dynamics (but not statics)."""

        return self._mass_factors(self.omegak)

    def get_o_nmm(self):
        """Returns the dynamical mass factors of the atoms with open paths."""

        return self._mass_factors(self.o_omegak)

    def has_scaled_masses(self):
        """Returns True if the dynamical mass factors depend on the
        frequencies of the free ring polymer (and so on the temperature): for
        the manual, pa-cmd and wmax-cmd modes with more than one bead. The
        factors are otherwise all ones."""

        return self.nbeads > 1 and self.mode in SCALED_MASS_MODES

    def _mass_factors(self, omegak):
        """Returns the dynamical mass factors for the normal-mode frequencies
        `omegak`, and checks that the frequencies and the mode given in input
        are consistent with the number of beads."""

        # whether the factors follow omegak is decided by the dependencies set
        # in bind, which a change of mode afterwards would not update
        if self.has_scaled_masses() != self._scaled_masses:
            raise ValueError(
                f"Cannot change the normal-mode mode to '{self.mode}' after binding: "
                "the dependency of the dynamical mass factors on the temperature "
                "is set when binding."
            )
        omegak = to_numpy(omegak)
        dmf = np.ones(self.nbeads, float)
        if self.mode == "rpmd":
            if len(self.nm_freqs) > 0:
                warning("nm.frequencies will be ignored for RPMD mode.", verbosity.low)
        elif self.mode == "eco":
            # eco changes the spring frequencies (statics), not the dynamical masses
            pass
        elif self.mode == "manual":
            if len(self.nm_freqs) != self.nbeads - 1:
                raise ValueError(
                    "Manual path mode requires (nbeads-1) frequencies, one for each internal mode of the path."
                )
            for b in range(1, self.nbeads):
                sk = omegak[b] / self.nm_freqs[b - 1]
                dmf[b] = sk**2
        elif self.mode == "pa-cmd":
            if len(self.nm_freqs) > 1:
                warning(
                    "Only the first element in nm.frequencies will be considered for PA-CMD mode.",
                    verbosity.low,
                )
            if len(self.nm_freqs) == 0:
                raise ValueError(
                    "PA-CMD mode requires the target frequency of all the internal modes."
                )
            for b in range(1, self.nbeads):
                sk = omegak[b] / self.nm_freqs[0]
                info(
                    " ".join(
                        [
                            "NM FACTOR",
                            str(b),
                            str(sk),
                            str(omegak[b]),
                            str(self.nm_freqs[0]),
                        ]
                    ),
                    verbosity.medium,
                )
                dmf[b] = sk**2
        elif self.mode == "wmax-cmd":
            if len(self.nm_freqs) > 2:
                warning(
                    "Only the first two element in nm.frequencies will be considered for WMAX-CMD mode.",
                    verbosity.low,
                )
            if len(self.nm_freqs) < 2:
                raise ValueError(
                    "WMAX-CMD mode requires [wmax, wtarget]. The normal modes will be scaled such that the first internal mode is at frequency wtarget and all the normal modes coincide at frequency wmax."
                )
            wmax = self.nm_freqs[0]
            wt = self.nm_freqs[1]
            for b in range(1, self.nbeads):
                sk = 1.0 / np.sqrt(
                    (wt) ** 2
                    * (1 + (wmax / omegak[1]) ** 2)
                    / (wmax**2 + (omegak[b]) ** 2)
                )
                dmf[b] = sk**2

        return xp.asarray(dmf)

    def get_dynm3(self):
        """Returns an array with the dynamical masses of individual atoms in the normal modes representation."""

        m3 = self.beads.m3
        dm3 = m3 * self.nm_factor[:, None]

        # dynamical masses for the open paths
        if len(self.open_paths) > 0:
            opc = self.open_paths_coords
            dm3 = xp_setitem(
                dm3, (slice(None), opc), m3[:, opc] * self.o_nm_factor[:, None]
            )
        return dm3

    def get_vspring(self):
        """Returns the total spring energy."""

        # classical simulation - do nothing!
        vspring = 0.0
        if self.nbeads == 1:
            return vspring

        if len(self.bosons) < self.natoms:
            # computes harmonic potential in normal-modes representation
            qnm = self.qnm
            sqnm = qnm * self.beads.sm3
            q2 = (sqnm**2).sum(axis=1)

            vspring += (self.omegak2 * q2).sum()

            # correction for open paths
            if len(self.open_paths) > 0:
                o_q2 = (sqnm[:, self.open_paths_coords] ** 2).sum(axis=1)
                vspring += ((self.o_omegak**2 - self.omegak2) * o_q2).sum()

            # correction for bosons
            for j in self.bosons:
                vspring -= xp.sum(
                    self.beads.m[j]
                    * self.omegak**2
                    * (
                        qnm[:, 3 * j] ** 2
                        + qnm[:, 3 * j + 1] ** 2
                        + qnm[:, 3 * j + 2] ** 2
                    )
                )

            vspring *= 0.5

        if len(self.bosons) > 0:
            vspring += self.exchange_potential.vspring_and_fspring[0]

        return vspring

    def get_fspring(self):
        """Returns the spring forces."""

        # classical simulation - do nothing!
        fspring = xp.zeros_like(self.qnm)
        if self.nbeads == 1:
            return fspring

        if len(self.bosons) < self.natoms:
            # spring forces (this is only the closed path version -
            # open path correction is applied in the propagator)
            qnm = self.qnm
            fspringnm = -self.beads.m3 * self.omegak[:, None] ** 2 * qnm

            # overrides the forces of open paths
            if len(self.open_paths) > 0:
                opc = self.open_paths_coords
                o_fspringnm = (
                    -self.beads.m3[:, opc] * self.o_omegak[:, None] ** 2 * qnm[:, opc]
                )
                fspringnm = xp_setitem(fspringnm, (slice(None), opc), o_fspringnm)

            fspring += self.transform.nm2b(fspringnm)

        if len(self.bosons) > 0:
            # overwrites the spring forces for the bosonic particles
            fspring = fspring.reshape(self.nbeads, self.natoms, 3)
            fspring[:, self.bosons, :] = self.exchange_potential.vspring_and_fspring[1]
            fspring = fspring.reshape(self.nbeads, 3 * self.natoms)

        return fspring

    def free_babstep(self):
        """
        Numerical propagator in Cartesian coordinates.
        So the propagation is done through a velocity verlet step with a time step that is
        self.nmts smaller than the one for the physical forces.
        All beads of all atoms are propagated in one step.
        Works for both distinguishable particles and bosons. Difference is in fspring.
        """

        if self.nbeads == 1:
            pass
        else:
            # Since the dynamics are done in Cartesian coordinates below (including all modes),
            # I need to revert centroid step done separately in qcstep
            self.qnm_[0, :] -= self.pnm[0, :] / self.beads.m3[0] * self.dt

            # Free ring polymer dynamics are done with smaller time step detlat = dt/nmts
            dt = self.dt / self.nmts

            for j in range(0, self.nmts):
                self.beads.p_ += 0.5 * dt * self.fspring
                self.beads.q_ += dt * self.beads.p / self.beads.m3
                # The depend machinery will take care of automatically calculating
                # the forces at the updated positions.
                self.beads.p_ += 0.5 * dt * self.fspring

    def free_qstep(self):
        """Position propagator for the free ring polymer.

        The basic propagator is based on a normal mode transformation, and
        works for closed and open paths. Note that the propagator works in mass
        scaled coordinates, so that the propagator matrix can be determined
        independently from the particular atom masses, and so the same propagator
        will work for all the atoms in the system. All the ring polymers are
        propagated at the same time by a matrix multiplication.
        A special Cartesian propagator is used for bosonic exchange.

        In gyro-gauge RPMD, a gauge field couples the two degenerate modes of
        each pair by a force perpendicular to their velocity, which does no
        work: the conserved quantity and the canonical distribution are those
        without the field. The momenta are the kinetic ones, mass times
        velocity, as without field, so they are not shifted when a field is
        switched on.

        Also note that the centroid coordinate is propagated in qcstep, so is
        not altered here.
        """

        if self.nbeads == 1:
            pass

        elif self.propagator == "bab":
            if len(self.open_paths) > 0:
                raise NotImplementedError(
                    """@Normalmodes : Open path propagator not implemented for bosons. 
                    Feel free to implement it if you want to use it :) """
                )

            self.gammak_.get()  # refuses fields that were set during the run
            self.free_babstep()

        else:
            if len(self.bosons) > 0:
                raise NotImplementedError(
                    "@Normalmodes : Bosonic forces not compatible right now with the exact or Cayley propagators."
                )

            if self.has_gauge():
                new_pnm, new_qnm = _free_gauge_step(
                    self.pnm,
                    self.qnm,
                    self.prop_pq_ms,
                    self.prop_gauge,
                    self.beads.m3,
                )
            else:
                # the propagator holds that of the open paths for their atoms
                new_pnm, new_qnm = _free_rp_step(self.pnm, self.qnm, self.prop_pq_ms)
            # updates the "real" vectors
            self.pnm_[1:] = new_pnm
            self.qnm_[1:] = new_qnm

    def get_kins(self):
        """Gets the MD kinetic energy for all the normal modes.

        Returns:
           A list of the kinetic energy for each NM.

        """
        # the dynamical masses include the mass scaling of the modes, which
        # differs between closed and open paths
        return 0.5 * (self.pnm**2 / self.dynm3).sum(axis=1)

    def get_kin(self):
        """Gets the total MD kinetic energy.

        Note that this does not correspond to the quantum kinetic energy estimate
        for the system.

        Returns:
           The sum of the kinetic energy of each NM in the path.
        """

        return self.kins.sum()

    def get_kstress(self):
        """Calculates the total MD kinetic stress tensor.

        Note that this does not correspond to the quantum kinetic stress tensor
        estimate for the system.

        Returns:
           The sum of the MD kinetic stress tensor contributions from each NM.
        """

        # momenta scaled by the dynamical masses
        spnm = self.pnm / xp.sqrt(self.dynm3)
        spnm = spnm.reshape(-1, 3)  # reshape for quick outer product
        return spnm.T @ spnm


dproperties(
    NormalModes,
    [
        "nmts",
        "dt",
        "mode",
        "transform_method",
        "propagator",
        "nm_freqs",
        "gauge_mode",
        "gauge",
        "gammak",
        "bosons",
        "qnm",
        "pnm",
        "fnm",
        "omegan",
        "omegan2",
        "omegak",
        "omegak2",
        "o_omegak",
        "nm_factor",
        "o_nm_factor",
        "dynm3",
        "dynomegak",
        "prop_pq",
        "prop_pq_ms",
        "o_prop_pq",
        "prop_gauge",
        "kins",
        "kin",
        "kstress",
        "vspring",
        "fspring",
    ],
)
