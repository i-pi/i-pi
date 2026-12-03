"""A class that runs the simulation and outputs results.

The root class for the whole simulation. Contains references to all the top
level objects used in the simulation, and controls all the steps that are
not inherently system dependent, like the running of each time step,
choosing which properties to initialise, and which properties to output.
"""

# This file is part of i-PI.
# i-PI Copyright (C) 2014-2015 i-PI developers
# See the "licenses" directory for full license information.

import tracemalloc
import time
from copy import deepcopy
from functools import partial

from ipi.utils import scheduler
from ipi.utils.depend import depend_value, dpipe, dproperties
from ipi.utils.io.inputs.io_xml import xml_parse_file, xml_parse_string, xml_write
from ipi.utils.io.inputs.io_json import json_parse_file, json_parse_string
from ipi.utils.messages import verbosity, info, warning, banner
from ipi.utils.softexit import softexit
from ipi.utils.array_backend import jit_enabled
from ipi.engine.jit import compile_steps
import ipi.engine.outputs as eoutputs
import ipi.inputs.simulation as isimulation
import threading

__all__ = ["Simulation"]


class Simulation:
    """Main simulation object.

    Contains all the references and the main dynamics loop. Also handles the
    initialisation and output.

    Attributes:
        prng: A random number generator object.
        mode: A string specifying what kind of simulation will be run.
        fflist: A list of forcefield objects that can be called to compute energy and forces
        syslist: A list of physical systems
        prng: A random number generator.
        tsteps: The total number of steps.
        ttime: The wall clock time (in seconds).
        outtemplate: A template output object to be used to generate the outputs
            list. This will be used for each of the systems.
        outputs: A list of output objects that should be printed during the run
        paratemp: A helper object for parallel tempering simulations
        chk: A checkpoint object which is kept up-to-date in case of emergency exit
        read_only: If set to true, it creates the simulation object but doesn't  initialize/open the sockets

    Depend objects:
        step: The current simulation step.
    """

    @staticmethod
    def load_from_xml(
        xml_input,
        custom_verbosity=None,
        sockets_prefix=None,
        request_banner=False,
        read_only=False,
        post_init_hook=None,
    ):
        """Load an XML input file and return a `Simulation` object.

        Arguments:
            xml_input (str | file): XML-formatted string, or open file handle
            custom_verbosity (str): If not `None`, overrides the verbosity
                specified by the input file.
            request_banner (bool): Whether to print the i-PI banner,
                if verbosity is higher than 'quiet'.
            sockets_prefix (str): Use the specified prefix for all Unix domain sockets.
            read_only (bool): If set to true, it creates the simulation object but
                doesn't open the sockets or the outputs.
            post_init_hook (function): If provided, this function is called
                after the simulation object is created, with the simulation object
                as the only argument. This can be used to modify the simulation
                before it is bound and started.
        """

        # parse the file
        if type(xml_input) is str:
            try:
                xmlrestart = json_parse_string(xml_input)
            except ValueError as json_err:
                try:
                    xmlrestart = xml_parse_string(xml_input)
                except Exception as xml_err:
                    raise ValueError(
                        "Input is neither valid JSON nor valid XML. "
                        f"JSON error: {json_err}; XML error: {xml_err}"
                    )
        elif (
            hasattr(xml_input, "name")
            and isinstance(xml_input.name, str)
            and xml_input.name.endswith(".json")
        ):
            xmlrestart = json_parse_file(xml_input)
        else:
            xmlrestart = xml_parse_file(xml_input)

        # prepare the simulation input object
        input_simulation = isimulation.InputSimulation()

        # check the input and partition it appropriately
        input_simulation.parse(xmlrestart.fields[0][1])

        # override verbosity if requested
        if custom_verbosity is None:
            # Get from the input file
            custom_verbosity = input_simulation.verbosity.fetch()
        input_simulation.verbosity.value = custom_verbosity

        if sockets_prefix is None:
            # Get from the input file
            sockets_prefix = input_simulation.sockets_prefix.fetch()
        input_simulation.sockets_prefix.value = sockets_prefix

        # print banner if not suppressed and simulation verbose enough
        if request_banner and input_simulation.verbosity.value != "quiet":
            banner()

        # create the simulation object
        simulation = input_simulation.fetch()

        # echo the input file if verbose enough
        if verbosity.medium:
            print(" --- begin input file content ---")
            print(xml_write(xmlrestart))
            print(" ---  end input file content  ---")

        # call any post-initialization hook
        if post_init_hook is not None:
            post_init_hook(simulation)

        # pipe between the components of the simulation
        simulation.bind(read_only)

        return simulation

    def __init__(
        self,
        mode,
        syslist,
        fflist,
        outputs,
        prng,
        smotion=None,
        step=0,
        tsteps=1000,
        ttime=0,
        interleave=False,
        safe_stride=1,
        sockets_prefix="ipi_",
    ):
        """Initialises Simulation class.

        Args:
            mode: What kind of simulation is this
            syslist: A list of system objects
            fflist: A list of forcefield objects
            prng: A random number object.
            smotion: A "super-motion" class specifying what to do with different system replicas
            outputs: A list of output objects.
            step: An optional integer giving the current simulation time step.
                Defaults to 0.
            tsteps: An optional integer giving the total number of steps. Defaults
                to 1000.
            ttime: The simulation running time. Used on restart, to keep a
                cumulative total.
        """

        info(" @simulation: Initializing simulation object ", verbosity.low)
        self.prng = prng
        self.mode = mode
        self.interleave = interleave
        self.safe_stride = safe_stride
        self.sockets_prefix = sockets_prefix

        self.syslist = syslist
        for s in syslist:
            s.prng = self.prng  # bind the system's prng to self prng
            if threading.current_thread() == threading.main_thread():
                info(
                    "@ RANDOM SEED: The seed used in this calculation was "
                    + str(self.prng.seed),
                    verbosity.low,
                )
            s.init.init_stage1(s)

        # TODO - does this have any meaning now that we introduce the smotion class?
        if self.mode == "md" and len(syslist) > 1:
            warning(
                "Multiple systems will evolve independently in a '"
                + self.mode
                + "' simulation."
            )

        self.fflist = {}
        for f in fflist:
            self.fflist[f.name] = f

        self.outtemplate = outputs

        self.step_ = depend_value(name="step", value=step)
        self.tsteps = tsteps
        self.ttime = ttime
        self.smotion = smotion

        self.chk = None
        # whether the steps are compiled (--jit), as set when the simulation is bound
        self.jit = False
        self.finished = False
        self.exit_status = "success"
        self.exit_message = " @ SIMULATION: Exiting cleanly."

    def bind(self, read_only=False):
        """Calls the bind routines for all the objects in the simulation.

        Args:
            read_only: If set to true, it creates the simulation object but
                doesn't open the sockets or the outputs.
        """

        if self.tsteps <= self.step:
            raise ValueError(
                "Simulation has already run for total_steps, will not even start. "
                "Modify total_steps or step counter to continue."
            )

        # initializes the output maker so it can be passed around to systems
        f_start = self.step == 0  # special operations if we're starting from scratch
        if f_start:
            mode = "w"
        else:
            mode = "a"
        self.output_maker = eoutputs.OutputMaker(self.outtemplate.prefix, f_start)

        for s in self.syslist:
            # binds important computation engines
            s.bind(self)

        if read_only:  # returns before we open the sockets
            return

        self.jit = jit_enabled()
        if self.jit:
            compile_steps(self)

        # start forcefields here so we avoid having a shitload of files printed
        # out only to find the socket is busy or whatever prevented starting them
        for k, f in self.fflist.items():
            f.bind(self.output_maker)
            f.start()

        # Checks for repeated filenames.
        filename_list = [x.filename for x in self.outtemplate]
        if len(filename_list) > len(set(filename_list)):
            raise ValueError(
                "Output filenames are not unique. Modify filename attributes."
            )

        self.outputs = []
        for o in self.outtemplate:
            dco = deepcopy(o)  # avoids overwriting the actual filename
            if self.outtemplate.prefix != "":
                dco.filename = self.outtemplate.prefix + "." + o.filename
            if (
                type(dco) is eoutputs.CheckpointOutput
            ):  # checkpoints are output per simulation
                dco.bind(self)
                dpipe(
                    dco.step_, o.step_
                )  # makes sure that the checkpoint step is updated also in the template
                self.outputs.append(dco)
            else:  # properties and trajectories are output per system
                isys = 0
                for s in self.syslist:  # create multiple copies
                    no = deepcopy(dco)
                    if s.prefix != "":
                        no.filename = s.prefix + "_" + no.filename
                    no.bind(s, mode)
                    self.outputs.append(no)
                    if f_start:  # starting of simulation, print headers (if any)
                        no.print_header()
                    isys += 1

        self.chk = eoutputs.CheckpointOutput("RESTART", 1, True, 0)
        self.chk.bind(self)

        if self.smotion is not None:
            self.smotion.bind(self.syslist, self.prng, self.output_maker)

        # registers the softexit routine, and the checkpoint that the
        # watchdog writes if the main thread hangs
        softexit.register_function(self.softexit)
        softexit.register_emergency(self.chk.write, store=False)
        softexit.start(self.ttime)
        # until a run ends, an exit goes back to the state stored by chk.bind
        softexit.rollback = True

        # starts tracemalloc to debug memory leaks
        if verbosity.debug:
            tracemalloc.start(10)

    def softexit(self):
        """Deals with a soft exit request.

        Tries to ensure that a consistent restart checkpoint is
        written out.
        """

        if self.step < self.tsteps:
            self.step += 1
        if not softexit.rollback:
            info(
                " @simulation.softexit: Saving the latest status at the end of the step"
            )
            self.chk.store()

        self.chk.write(store=False)

    def run(self, write_outputs=True):
        """Runs the simulation.

        Does all the simulation steps, and outputs data to the appropriate files
        when necessary.
        """

        # an exit goes back to the last stored state until the run ends
        softexit.rollback = True
        try:
            # prints inital configuration -- only if we are not restarting
            if self.step == 0 and write_outputs and not softexit.triggered:
                self.step = -1
                self.write_outputs()
                self.step = 0
        except SystemExit:
            # raised by a soft exit made while waiting for forces
            if not softexit.triggered:
                raise

        # saves the state to go back to if a step gets interrupted by a (soft) exit
        self.store()

        steptime = 0.0
        first_step = True

        cstep = 0
        # tptime = 0.0
        # tqtime = 0.0
        # tttime = 0.0
        ttot = 0.0
        # main MD loop
        for self.step in range(self.step, self.tsteps):
            # stores the state before doing a step.
            # this is a bit time-consuming but makes sure that we can honor soft
            # exit requests without screwing the trajectory

            steptime = -time.time()
            # makes the exit requested meanwhile
            softexit.check()
            if softexit.triggered or self.finished:
                break

            try:
                self.run_step(self.step)
                if softexit.triggered or self.finished:
                    # Don't write if we are about to exit.
                    break
                if write_outputs:
                    self.write_outputs()
            except SystemExit:
                # raised by a soft exit made while waiting for forces, which
                # goes back to the stored state, outputs included
                if not softexit.triggered:
                    raise
                break

            # save a consistent state of the simulation that will be saved as a RESTART file in case of premature (soft) exit
            # a checkpoint written at this step is also a state to go back to,
            # so that the outputs are truncated consistently with it
            if (self.step + 1) % self.safe_stride == 0 or any(
                isinstance(o, eoutputs.CheckpointOutput) and o.active()
                for o in self.outputs
            ):
                self.store(self.step + 1)

            steptime += time.time()
            ttot += steptime
            cstep += 1

            if (
                verbosity.high
                or (verbosity.medium and self.step % 100 == 0)
                or (verbosity.low and self.step % 1000 == 0)
            ):
                info(
                    " @simulation.run: Average timings at MD step % 7d. t/step: %10.5e"
                    % (self.step, ttot / cstep)
                )
                cstep = 0
                ttot = 0.0

                # tracemalloc memory traces
                if verbosity.debug:
                    snapshot = tracemalloc.take_snapshot()
                    top_stats = snapshot.statistics("lineno")
                    info(" # DEBUG # Top 10 memory allocations: ")
                    for stat in top_stats[:10]:
                        info(stat)
                    top_stats = snapshot.statistics("traceback")
                    info(" # DEBUG # Trace of the top memory allocation:")
                    for line in top_stats[0].traceback.format():
                        info(line)

            # the step and its outputs are complete: an exit requested
            # meanwhile (signal, EXIT file, wall-clock time) is made here,
            # from the current state, without going back to the stored one
            # an EXIT file there from the start stops the run after one step
            softexit.poll(force=first_step)
            first_step = False
            if softexit.requested is not None:
                if self.step + 1 < self.tsteps:
                    softexit.rollback = False
                    softexit.cleanup()
                break

        # if the run was not interrupted, the current state is the one to restart from
        softexit.rollback = softexit.triggered

    def store(self, step=None):
        """Stores the state that a soft exit goes back to if it interrupts
        the next steps, at which the outputs start recording their positions
        again, to be truncated with it.

        Args:
           step: The step to restart from, if not the current one.
        """

        with softexit.io_lock:
            self.chk.store()
            if step is not None:
                self.chk.status.step.store(step)
            softexit.stored()

    def write_outputs(self):
        """Writes all the outputs that are active at this step.

        A soft exit made while they are written (e.g. while an estimator
        waits for forces) truncates them to the last stored state. With
        `interleave`, the outputs of each system are written in a task of
        their own, so that the forces they need are computed together with
        those of the other systems. The checkpoints, which read all the
        systems, are written afterwards.
        """

        def write(outputs):
            for o in outputs:
                o.write()

        if self.interleave and len(self.syslist) > 1:
            system_outputs = [
                [o for o in self.outputs if getattr(o, "system", None) is s]
                for s in self.syslist
            ]
            scheduler.run([partial(write, outputs) for outputs in system_outputs])
            write([o for o in self.outputs if getattr(o, "system", None) is None])
        else:
            write(self.outputs)

    def run_step(self, step):
        """Makes a step of all the systems, and then of the motion that
        couples them. With `interleave`, each system makes its step in a task,
        and the tasks run in turn while the others wait for forces, unless the
        steps are compiled (`--jit`): the systems then make their steps one
        after the other, and the first one makes the steps of all of them if
        they are compiled together (see ipi.engine.jit)."""

        if len(self.syslist) > 1 and self.interleave and not self.jit:
            scheduler.run([partial(s.motion.step, step=step) for s in self.syslist])
            if softexit.triggered:
                return
            for s in self.syslist:
                if s.motion.finished:
                    self.finished = True
                    self.exit_status = s.motion.exit_status or "success"
                    self.exit_message = s.motion.exit_message
            if self.finished:
                return
        else:
            for s in self.syslist:
                s.motion.step(step=step)
                if softexit.triggered:
                    return
                if s.motion.finished:
                    self.finished = True
                    self.exit_status = s.motion.exit_status or "success"
                    self.exit_message = s.motion.exit_message
                    return

        # does the "super motion" step
        if self.smotion is not None:
            self.smotion.step(step)

        if not softexit.triggered:
            self.update_weights(step)

    def update_weights(self, step):
        """Switches the weights of the forces of the systems that vary them
        (`vary_weight`) at the end of step `step`, so that the outputs of the
        step and the next step see the new weights. With `interleave`, the
        systems switch in tasks, so that the forces of the component switched
        on, which the work needs, are computed together."""

        systems = [s for s in self.syslist if s.vary_weight]
        if len(systems) > 1 and self.interleave and not self.jit:
            scheduler.run([partial(s.update_weights, step) for s in systems])
        else:
            for s in systems:
                s.update_weights(step)

    def stop(self):
        for k, f in self.fflist.items():
            f.stop()


dproperties(Simulation, ["step"])
