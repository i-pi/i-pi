Scripting interface
===================

This is a simple demonstration of using i-PI within a Python script.
The `ipi.scripting` module contain some helper functions to construct
an XML input file, and a `InteractiveSimulation` object that provides
an interface to run, and access the properties, of an i-PI simulation.
Any valid XML input file can also be used.

This example uses a simple `<ffdirect>` PES, but it is also possible 
to run with an external driver, that has to be launched after the 
simulation is initialized, but before it is run. `run-socket.py` shows
how to do this with the Python driver and a UNIX socket; call
`sim.stop()` at the end to close the socket and shut down the driver.

The class outputs files if required in the XML file, and unless it is
disabled in the `run` method,  but also provides a way to dump the 
configurations and compute the properties interactively. 
ALL input and output properties here are taken to use ASE units, since
it is expected that this API will be most useful to users who are
familiar with an ASE workflow.

`run-vvac.py` shows how to analyse a simulation while it runs: a function
passed as `step_callback` is called with the simulation object before the
first step and after each step, and is used to accumulate the velocity
autocorrelation function (with two different strides) without storing the
trajectory. It also shows how to chain two simulations, an equilibration and
a production run, and how to remove from the spectrum the broadening due to
the thermostat of the production run (`ipi.utils.tools.gle_deconvolute_spectrum`).
