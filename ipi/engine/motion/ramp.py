"""Holds the algorithms to perform replica exchange.

Algorithms implemented by Robert Meissner and Riccardo Petraglia, 2016
"""

# This file is part of i-PI.
# i-PI Copyright (C) 2014-2016 i-PI developers
# See the "licenses" directory for full license information.


import numpy as np

from ipi.engine.motion import Motion
from ipi.utils.messages import verbosity, warning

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
    `total_steps` steps, and leaves them alone afterwards. Each step covers
    1/(steps left) of the way that is left to `h_end`, from the current
    weights, so that a restart goes on from the weights of the checkpoint,
    also if `total_steps` or `h_end` are changed. The change of the energy at
    each step, at fixed positions and momenta, is the work done on the system:
    it is accumulated in `work` (summed over the beads) and removed from the
    conserved quantity.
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

    def bind(self, ens, beads, nm, cell, bforce, prng, omaker):
        super(HamiltonianRamp, self).bind(ens, beads, nm, cell, bforce, prng, omaker)
        if not len(self.h_start) == len(self.h_end) == len(ens.hweights):
            raise ValueError(
                "h_start and h_end of ham_ramp must have one weight for each of "
                f"the {len(ens.hweights)} force components"
            )
        if self.total_steps < 1:
            raise ValueError(
                "ham_ramp needs total_steps, the number of steps of the ramp, "
                f"which must be at least 1 (it is {self.total_steps})"
            )
        if self.current_step == 0:
            # the ramp sets the weights from the start, also if they differ
            # from the hamiltonian_weights of the ensemble
            ens.hweights = self.h_start.copy()
            return

        # in a restart the weights are those of the checkpoint: setting them
        # here would do a work that is not accounted for
        weights = np.array(ens.hweights)
        x = min(self.current_step / self.total_steps, 1.0)
        expected = (1 - x) * self.h_start + x * self.h_end
        if not np.allclose(weights, expected, rtol=0, atol=1e-6):
            # a ramp that is made shorter than the steps done ends at the next one
            self.current_step = min(self.current_step, self.total_steps - 1)
            warning(
                f"The hamiltonian_weights {weights.tolist()} are not those of step "
                f"{self.current_step} of a ham_ramp of {self.total_steps} steps from "
                f"h_start: the ramp goes on from them, and reaches h_end in "
                f"{self.total_steps - self.current_step} steps",
                verbosity.low,
            )

    def step(self, step=None):
        """Moves the Hamiltonian weights one step along the ramp."""

        left = self.total_steps - self.current_step
        if left <= 0:
            return
        self.current_step += 1
        # the energy changes with the weights, at fixed positions and momenta
        econs = self.ensemble.econs
        weights = np.array(self.ensemble.hweights)
        self.ensemble.hweights = self.h_end + (weights - self.h_end) * (left - 1) / left
        work = float(self.ensemble.econs - econs)
        self.work += work
        self.ensemble.eens -= work
