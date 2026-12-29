"""Deals with creating the ensembles class.

Copyright (C) 2013, Joshua More and Michele Ceriotti

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program. If not, see <http.//www.gnu.org/licenses/>.


Classes:
   InputEnsemble: Deals with creating the Ensemble object from a file, and
      writing the checkpoints.
"""

import numpy as np

from ipi.engine.motion import *
from ipi.utils.inputvalue import *
from ipi.utils.units import *

__all__ = ["InputTemperatureRamp", "InputPressureRamp", "InputHamiltonianRamp"]


class InputTemperatureRamp(InputDictionary):
    """Temperature ramp options.

    Contains options controlling a temperature ramp (quench/heating)

    """

    fields = {
        "t_start": (
            InputValue,
            {
                "dtype": float,
                "dimension": "energy",
                "default": 1.0,
                "help": "Initial temperature",
            },
        ),
        "t_end": (
            InputValue,
            {
                "dtype": float,
                "dimension": "energy",
                "default": 1.0,
                "help": "Final temperature",
            },
        ),
        "logscale": (
            InputValue,
            {
                "dtype": bool,
                "default": False,
                "help": "Change temperature on a logarihthmic scale.",
            },
        ),
        "total_steps": (
            InputValue,
            {"dtype": int, "default": 0, "help": "Total number of steps for the ramp"},
        ),
        "current_step": (
            InputValue,
            {"dtype": int, "default": 0, "help": "Current step along the ramp"},
        ),
    }

    default_help = """TemperatureRamp Motion class. It just updates the ensemble
                    temperature in steps, between the indicated temperatures, and
                    then holds to the highest value. It should typically be combined
                    with a dynamics class and thermostats, using a MultiMotion."""
    default_label = "TRAMP"

    def store(self, ramp):
        if ramp == {}:
            return
        self.t_start.store(ramp.t_start)
        self.t_end.store(ramp.t_end)
        self.logscale.store(ramp.logscale)
        self.total_steps.store(ramp.total_steps)
        self.current_step.store(ramp.current_step)

    def fetch(self):
        rv = super(InputTemperatureRamp, self).fetch()
        return rv


class InputPressureRamp(InputDictionary):
    """Pressure ramp options.

    Contains options controlling a pressure ramp

    """

    fields = {
        "p_start": (
            InputValue,
            {
                "dtype": float,
                "dimension": "pressure",
                "default": 1.0,
                "help": "Initial pressure",
            },
        ),
        "p_end": (
            InputValue,
            {
                "dtype": float,
                "dimension": "pressure",
                "default": 1.0,
                "help": "Final pressure",
            },
        ),
        "logscale": (
            InputValue,
            {
                "dtype": bool,
                "default": False,
                "help": "Change pressure on a logarihthmic scale.",
            },
        ),
        "total_steps": (
            InputValue,
            {"dtype": int, "default": 0, "help": "Total number of steps for the ramp"},
        ),
        "current_step": (
            InputValue,
            {"dtype": int, "default": 0, "help": "Current step along the ramp"},
        ),
    }

    default_help = """PressureRamp Motion class. It just updates the ensemble
                    pressure in steps, between the indicated values, and
                    then holds to the highest value. It should typically be combined
                    with a dynamics class and barostats, using a MultiMotion."""

    default_label = "PRAMP"

    def store(self, ramp):
        if ramp == {}:
            return
        self.p_start.store(ramp.p_start)
        self.p_end.store(ramp.p_end)
        self.logscale.store(ramp.logscale)
        self.total_steps.store(ramp.total_steps)
        self.current_step.store(ramp.current_step)

    def fetch(self):
        rv = super(InputPressureRamp, self).fetch()
        return rv


class InputHamiltonianRamp(InputDictionary):
    """Hamiltonian ramp options.

    Contains options controlling a ramp of the Hamiltonian weights

    """

    fields = {
        "h_start": (
            InputArray,
            {
                "dtype": float,
                "default": np.zeros(0),
                "help": "Initial Hamiltonian weights, one for each force component",
            },
        ),
        "h_end": (
            InputArray,
            {
                "dtype": float,
                "default": np.zeros(0),
                "help": "Final Hamiltonian weights, one for each force component",
            },
        ),
        "total_steps": (
            InputValue,
            {
                "dtype": int,
                "default": 0,
                "help": "Total number of steps for the ramp. It must be given, and at least 1. If it is changed in a restart, the ramp goes on from the current weights to reach h_end at the new step.",
            },
        ),
        "current_step": (
            InputValue,
            {
                "dtype": int,
                "default": 0,
                "help": "Current step along the ramp. Written in the checkpoints: if it is not 0, the ramp goes on from the hamiltonian_weights of the ensemble, and h_start is not used.",
            },
        ),
        "work": (
            InputValue,
            {
                "dtype": float,
                "dimension": "energy",
                "default": 0.0,
                "help": "Work done on the system by the ramp so far, summed over the beads. Written in the checkpoints, so that it accumulates over restarts.",
            },
        ),
    }

    default_help = """HamiltonianRamp Motion class. It changes the hamiltonian_weights
                    of the ensemble linearly in steps, from h_start to h_end, and
                    then leaves them at h_end: the weight of the force component i is
                    the current value of weight i, in place of its weight attribute.
                    The change of the energy at each step is the non-equilibrium
                    work done on the system: it is removed from the conserved quantity,
                    and given by the property ham_ramp_work. The current weights are given by
                    hweights_component. At the start of the ramp, the hamiltonian_weights
                    given in the ensemble are replaced by h_start. It should be combined with a
                    dynamics class, using a MultiMotion."""
    default_label = "HRAMP"

    def store(self, ramp):
        if ramp == {}:
            return
        self.h_start.store(ramp.h_start)
        self.h_end.store(ramp.h_end)
        self.total_steps.store(ramp.total_steps)
        self.current_step.store(ramp.current_step)
        self.work.store(ramp.work)
