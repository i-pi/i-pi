"""Contains the class that deals with storing the state of a physical system.

Contains code used to hold the information which represents the state of
a system, including the particle positions and momenta, and the
forcefields which govern the interaction potential.
"""

# This file is part of i-PI.
# i-PI Copyright (C) 2014-2015 i-PI developers
# See the "licenses" directory for full license information.


from ipi.utils.array_backend import backend, to_numpy
from ipi.utils.depend import dpipe
from ipi.utils.messages import verbosity, info, warning
from ipi.engine.forces import Forces
from ipi.engine.properties import Properties, Trajectories

__all__ = ["System"]


class System:
    """Physical system object.

    Contains all the physical information. Also handles stepping and output.

    Attributes:
       beads: A beads object giving the atom positions.
       cell: A cell object giving the system box.
       fcomp: A list of force components that must act on each replica
       forces: A Forces object that actually compute energy and forces
       ensemble: An ensemble object giving the objects necessary for producing
          the correct ensemble.
       outputs: A list of output objects that should be printed during the run
       nm:  A helper object dealing with normal modes transformation
       properties: A property object for dealing with property output.
       trajs: A trajectory object for dealing with trajectory output.
       init: A class to deal with initializing the system.
       simul: The parent simulation object.
       vary_weight: The force component switched off linearly, while the
          other is switched on (see `update_weights`), or an empty string.
       vary_steps: The step at which this switch ends.
       noneq_work: The work done on the system by the switch, per bead.
    """

    def __init__(
        self,
        init,
        beads,
        nm,
        cell,
        fcomponents,
        ensemble=None,
        motion=None,
        prefix="",
        vary_weight="",
        vary_steps=0,
        noneq_work=0.0,
    ):
        """Initialises System class.

        Args:
           init: A class to deal with initializing the system.
           beads: A beads object giving the atom positions.
           cell: A cell object giving the system box.
           fcomponents: A list of force components that are active for each
              replica of the system.
           bcomponents: A list of force components that are considered as bias, and act on each
              replica of the system.
           ensemble: An ensemble object giving the objects necessary for
              producing the correct ensemble.
           nm: A class dealing with path NM operations.
           prefix: A string used to differentiate the output files of different
              systems.
           vary_weight: The name (or else the forcefield) of the one of two
              force components that is switched off linearly, while the other
              is switched on. Empty to keep the weights fixed.
           vary_steps: The step at which the switch ends, counted from the
              start of the simulation; 0 for the total number of steps.
           noneq_work: The work done by the switch so far, per bead (restarts).
        """

        info(" @system: Initializing system object ", verbosity.low)
        self.prefix = prefix
        self.init = init
        self.ensemble = ensemble
        self.motion = motion
        self.beads = beads
        self.cell = cell
        self.nm = nm

        self.fcomp = fcomponents
        self.forces = Forces()
        self.vary_weight = vary_weight
        self.vary_steps = vary_steps
        self.noneq_work = noneq_work

        self.properties = Properties()
        self.trajs = Trajectories()

    def bind(self, simul):
        """Calls the bind routines for all the objects in the system."""

        self.simul = simul  # keeps a handle to the parent simulation object

        # the motions, also within a multi motion, that cannot run with JAX
        motions = getattr(self.motion, "mlist", [self.motion])
        unsupported = [type(m).__name__ for m in motions if not m.jax_support]
        if backend() == "jax" and unsupported:
            raise ValueError(
                f"The motion {', '.join(unsupported)} cannot run with the JAX "
                "backend: use numpy or torch"
            )

        # binds important computation engines
        info(" @system.bind: Binding the forces ", verbosity.low)
        self.forces.bind(
            self.beads,
            self.cell,
            self.fcomp,
            self.simul.fflist,
            open_paths=self.nm.open_paths,
            output_maker=simul.output_maker,
            vary_weight=self.vary_weight,
        )
        self.nm.bind(self.ensemble, self.motion, beads=self.beads, forces=self.forces)
        self.ensemble.bind(
            self.beads,
            self.nm,
            self.cell,
            self.forces,
            self.simul.fflist,
            simul.output_maker,
        )
        self.motion.bind(
            self.ensemble,
            self.beads,
            self.nm,
            self.cell,
            self.forces,
            self.prng,
            simul.output_maker,
        )

        dpipe(self.nm.omegan2_, self.forces.omegan2_)

        self.init.init_stage2(self)

        # binds output management objects
        self.properties.bind(self)
        self.trajs.bind(self)

        self._bind_vary_weight()

    def _bind_vary_weight(self):
        """Fixes the step at which the switch of `vary_weight` ends: the total
        number of steps at the start, if it is not given. It is then written in
        the checkpoints, so that it stays the same when the scripting interface
        changes the number of steps of each run."""

        if not self.vary_weight:
            return
        if self.vary_steps < 0:
            raise ValueError(
                f"vary_steps must be positive (or 0 for total_steps), not {self.vary_steps}"
            )
        if self.vary_steps == 0:
            self.vary_steps = self.simul.tsteps
        if self.vary_steps <= self.simul.step and self.forces.vary_lambda < 1:
            warning(
                f"The switch of vary_weight ends at step {self.vary_steps}, which "
                f"is not after the current step {self.simul.step}: it is completed "
                "at the end of the next step",
                verbosity.low,
            )
        info(
            f" @system: the switch of vary_weight ends at step {self.vary_steps}",
            verbosity.low,
        )

    def update_weights(self, step):
        """Switches the weights of the forces (`vary_weight`) at the end of
        step `step` of the simulation (see Forces.update_weights).

        The switch changes the energy at fixed positions and momenta: this
        change is the work done on the system, which is accumulated in
        `noneq_work` (per bead, as the potential and the conserved quantity),
        and taken out of the conserved quantity through `ensemble.eens`, as for
        the hills of metadynamics. The energy includes the bias, which follows
        the weights of the physical forces in Hamiltonian replica exchange.
        """

        if not self.vary_weight or self.forces.vary_lambda >= 1:
            return
        econs = self.ensemble.econs
        self.forces.update_weights(step, self.vary_steps)
        work = float(to_numpy(self.ensemble.econs - econs))
        self.ensemble.eens -= work
        self.noneq_work += work / self.beads.nbeads
