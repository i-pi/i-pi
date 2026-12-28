#!/usr/bin/python
from ipi.scripting import (
    simulation_xml,
    forcefield_xml,
    motion_nvt_xml,
    InteractiveSimulation,
)
from ipi.utils.array_backend import to_numpy, xp
from ipi.utils.tools import AutocorrelationAccumulator, gle_deconvolute_spectrum
from ipi.utils.units import unit_to_internal
import numpy as np
import ase, ase.io

# Computes the velocity autocorrelation function while the simulation runs,
# without storing the trajectory, using a function that is called at each step

timestep = 0.5  # fs
data = ase.io.read("water-64.xyz")
forcefield = forcefield_xml(
    name="harmonic", mode="direct", pes="harmonic", parameters="{k1:1e-1}"
)

# A first simulation equilibrates the system with an aggressive local thermostat
sim_eq = InteractiveSimulation(
    simulation_xml(
        structures=data,
        forcefield=forcefield,
        motion=motion_nvt_xml(
            timestep=timestep * ase.units.fs,
            thermostat="langevin",
            tau=20 * ase.units.fs,
            # the potential pulls each atom to the origin, so the centre of
            # mass must be free to move
            fixcom=False,
        ),
        temperature=300,
        prefix="vvac-eq",
    )
)
sim_eq.run(2000)
print(f'# Equilibrated, temperature: {sim_eq.properties("temperature")}')

# The correlation functions are accumulated by these objects, that process
# the frames in blocks. The first one applies a window to the correlation
# function, that smooths the spectrum that is deconvoluted below. The second
# one stores only one frame every 4, which is cheaper but gives a spectrum
# that covers a smaller range of frequencies
dt = unit_to_internal("time", "femtosecond", timestep)
acf_fine = AutocorrelationAccumulator(
    maximum_lag=400,
    block_length=800,
    timestep=dt,
    spectral_windowing="cosine-hanning",
)
acf_coarse = AutocorrelationAccumulator(
    maximum_lag=100, block_length=200, timestep=dt, stride=4
)


# This is called with the simulation as argument before the first step, and
# after each step. It can access the full state of the simulation: here it
# fetches the mass-scaled velocities, so that all degrees of freedom contribute
# equally and the transform of the correlation function is the density of states
def accumulate(sim):
    beads = sim.syslist[0].beads
    velocities = to_numpy(beads.pc / xp.sqrt(beads.m3[0])).reshape(-1, 3)
    acf_fine.add(velocities)
    acf_coarse.add(velocities)


# The production simulation starts from the equilibrated positions and momenta,
# and uses the default "smart" thermostat. This is a generalized Langevin
# equation that acts on each degree of freedom, and broadens the peaks in
# the spectrum, in a way that can be predicted and corrected afterwards
sim = InteractiveSimulation(
    simulation_xml(
        structures=data,
        forcefield=forcefield,
        motion=motion_nvt_xml(
            timestep=timestep * ase.units.fs,
            target_timescale=1000 * ase.units.fs,
            fixcom=False,
        ),
        temperature=300,
        prefix="vvac",
    ),
    step_callback=accumulate,
)
sim.set_structures(sim_eq.get_structures())
sim.run(8000)

# Prints the correlation functions and their transforms, in atomic units.
# The two correlation functions agree at the lags they have in common
for name, acf in [("fine", acf_fine), ("coarse", acf_coarse)]:
    time, vvacf, vvacf_err, omega, fvvacf, fvvacf_err = acf.results()
    np.savetxt(f"vvac-{name}_acf.data", np.c_[time, vvacf, vvacf_err])
    nfreq = len(omega) // 2
    np.savetxt(f"vvac-{name}_facf.data", np.c_[omega, fvvacf, fvvacf_err][:nfreq])
    print(f"# {name}: {acf.nblocks} blocks, <v^2> = {vvacf[0] * 2 * np.pi / acf.dt}")

# Removes the effect of the thermostat from the spectrum, to recover that of
# the unperturbed dynamics. This needs the drift matrix of the thermostat
# (in atomic units, as the frequencies), that is fetched from the simulation
omega, fvvacf = acf_fine.results()[3:5]
nfreq = len(omega) // 2
drift = to_numpy(sim.syslist[0].motion.thermostat.A)
deconvoluted = gle_deconvolute_spectrum(omega[:nfreq], fvvacf[:nfreq], drift)
np.savetxt("vvac-fine_decfacf.data", np.c_[omega[:nfreq], deconvoluted])
