"""Holds the algorithms to perform replica exchange.

Algorithms implemented by Robert Meissner and Riccardo Petraglia, 2016
"""

# This file is part of i-PI.
# i-PI Copyright (C) 2014-2016 i-PI developers
# See the "licenses" directory for full license information.


import numpy as np

from ipi.engine.motion import Motion

__all__ = ["TemperatureRamp", "PressureRamp", "HamiltonianRamp"]


class TemperatureRamp(Motion):
    """Temperature ramp (quench/heat).

    Attributes:

    """

    def __init__(
        self,
        fixcom=False,
        fixatoms_dof=None,
        t_start=1.0,
        t_end=1.0,
        total_steps=0,
        current_step=0,
        logscale=True,
    ):
        """Initialises a temperature ramp motion

        Args:
        """

        super(TemperatureRamp, self).__init__()
        self.t_start = t_start
        self.t_end = t_end
        self.total_steps = total_steps
        self.current_step = current_step
        self.logscale = logscale

    def bind(self, ens, beads, nm, cell, bforce, prng, omaker):
        super(TemperatureRamp, self).bind(ens, beads, nm, cell, bforce, prng, omaker)

    def step(self, step=None):
        """Updates the ensemble temperature, everything else follows through.
        The change of the conserved quantity with the temperature, at fixed
        positions and momenta, is removed from it."""

        self.current_step += 1
        econs = self.ensemble.econs
        if self.current_step >= self.total_steps:
            self.ensemble.temp = self.t_end
        else:
            if self.logscale:
                self.ensemble.temp = self.t_start * (self.t_end / self.t_start) ** (
                    self.current_step * 1.0 / self.total_steps
                )
            else:
                self.ensemble.temp = (
                    self.t_start
                    + self.current_step * (self.t_end - self.t_start) / self.total_steps
                )
        self.ensemble.eens += econs - self.ensemble.econs


class PressureRamp(Motion):
    """Pressure ramp (quench/heat).

    Attributes:

    """

    def __init__(
        self,
        fixcom=False,
        fixatoms_dof=None,
        p_start=1.0,
        p_end=1.0,
        total_steps=0,
        current_step=0,
        logscale=True,
    ):
        """Initialises a temperature ramp motion

        Args:
        """

        super(PressureRamp, self).__init__()
        self.p_start = p_start
        self.p_end = p_end
        self.total_steps = total_steps
        self.current_step = current_step
        self.logscale = logscale

    def bind(self, ens, beads, nm, cell, bforce, prng, omaker):
        super(PressureRamp, self).bind(ens, beads, nm, cell, bforce, prng, omaker)

    def step(self, step=None):
        """Updates the ensemble pressure, everything else follows through.
        The change of the conserved quantity with the pressure, at fixed
        positions and momenta, is removed from it."""

        self.current_step += 1
        econs = self.ensemble.econs
        if self.current_step >= self.total_steps:
            self.ensemble.pext = self.p_end
        else:
            if self.logscale:
                self.ensemble.pext = self.p_start * (self.p_end / self.p_start) ** (
                    self.current_step * 1.0 / self.total_steps
                )
            else:
                self.ensemble.pext = (
                    self.p_start
                    + self.current_step * (self.p_end - self.p_start) / self.total_steps
                )
        self.ensemble.eens += econs - self.ensemble.econs


class HamiltonianRamp(Motion):
    """Ramp of the Hamiltonian weights of the ensemble.

    Moves `ensemble.hweights` linearly from `h_start` to `h_end` in
    `total_steps` steps, and leaves them alone afterwards. The change of the
    energy at each step, at fixed positions and momenta, is the work done on
    the system: it is accumulated in `work` (summed over the beads) and
    removed from the conserved quantity.
    """

    def __init__(
        self,
        fixcom=False,
        fixatoms_dof=None,
        h_start=None,
        h_end=None,
        total_steps=0,
        current_step=0,
        work=0.0,
    ):
        super(HamiltonianRamp, self).__init__()
        self.h_start = np.asarray(h_start, float)
        self.h_end = np.asarray(h_end, float)
        self.total_steps = total_steps
        self.current_step = current_step
        self.work = work

    def weights(self):
        """The weights at the current step of the ramp."""

        x = 1.0
        if self.current_step < self.total_steps:
            x = self.current_step / self.total_steps
        return (1 - x) * self.h_start + x * self.h_end

    def bind(self, ens, beads, nm, cell, bforce, prng, omaker):
        super(HamiltonianRamp, self).bind(ens, beads, nm, cell, bforce, prng, omaker)
        if not len(self.h_start) == len(self.h_end) == len(ens.hweights):
            raise ValueError(
                "h_start and h_end of ham_ramp must have one weight for each of "
                f"the {len(ens.hweights)} force components"
            )
        # the ramp sets the weights from the start, also if they differ from
        # the hamiltonian_weights of the ensemble
        ens.hweights = self.weights()

    def step(self, step=None):
        """Moves the Hamiltonian weights one step along the ramp."""

        if self.current_step >= self.total_steps:
            return
        self.current_step += 1
        # the energy changes with the weights, at fixed positions and momenta
        econs = self.ensemble.econs
        self.ensemble.hweights = self.weights()
        work = float(self.ensemble.econs - econs)
        self.work += work
        self.ensemble.eens -= work
