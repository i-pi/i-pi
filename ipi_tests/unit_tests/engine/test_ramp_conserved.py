"""The ramps of the temperature and of the pressure change the energy at fixed
positions and momenta, and remove that change from the conserved quantity."""

import xml.etree.ElementTree as ET

import numpy as np
import pytest

from ipi.utils.array_backend import to_numpy
from ipi_tests.unit_tests.engine.inputs import harmonic_input, pressure_input


def ramp_input(xml, kind, start, end, steps, logscale):
    """The input `xml`, with its motion followed by a ramp in a multi motion."""

    root = ET.fromstring(xml)
    system = root.find("system")
    dynamics = system.find("motion")
    system.remove(dynamics)
    multi = ET.SubElement(system, "motion", mode="multi")
    multi.append(dynamics)
    ramp = ET.SubElement(multi, "motion", mode=f"{kind}_ramp")
    options = ET.SubElement(ramp, f"{kind}_ramp")
    for key, value in {
        f"{kind}_start": start,
        f"{kind}_end": end,
        "total_steps": steps,
        "logscale": logscale,
    }.items():
        ET.SubElement(options, key).text = str(value)
    return ET.tostring(root, encoding="unicode")


def scalar(x):
    return float(np.array(to_numpy(x)))


def run_ramp(sim, steps, jump=lambda s, temp, pext: 0.0):
    """Runs `steps` steps one at a time. Returns the drift of the conserved
    quantity, the energy removed from it, and the sum over the steps of
    `jump(system, temp, pext)`, the change of the energy at a step given the
    temperature and the pressure before it."""

    s = sim.syslist[0]
    econs, eens, expected = scalar(s.ensemble.econs), scalar(s.ensemble.eens), 0.0
    for _ in range(steps):
        old = (scalar(s.ensemble.temp), scalar(s.ensemble.pext))
        sim.run(steps=1, write_outputs=False)
        expected += jump(s, *old)
    return (
        scalar(s.ensemble.econs) - econs,
        eens - scalar(s.ensemble.eens),
        expected,
    )


@pytest.mark.parametrize("logscale", [False, True])
def test_temperature_ramp_removes_the_change_of_the_spring_energy(simulation, logscale):
    """The spring energy of the ring polymer goes as the square of the
    temperature: its change at each step does not enter the conserved quantity."""

    def jump(s, temp, pext):
        return scalar(s.nm.vspring) * (1 - (temp / scalar(s.ensemble.temp)) ** 2)

    xml = harmonic_input(nbeads=4, timestep=0.01)
    with simulation(ramp_input(xml, "t", 0.1, 0.4, 50, logscale)) as sim:
        drift, removed, expected = run_ramp(sim, 60, jump)
        assert scalar(sim.syslist[0].ensemble.temp) == pytest.approx(0.4)
    assert removed == pytest.approx(expected, rel=1e-10)
    assert abs(drift) < 1e-3 * abs(removed)


@pytest.mark.parametrize("barostat", ["isotropic", "flexible"])
def test_pressure_ramp_removes_the_change_of_the_pressure_term(simulation, barostat):
    """The pressure enters the conserved quantity as P V for each bead: its
    change at each step does not enter the conserved quantity."""

    def jump(s, temp, pext):
        return (scalar(s.ensemble.pext) - pext) * scalar(s.cell.V) * s.beads.nbeads

    xml = pressure_input(barostat, nbeads=2)
    with simulation(ramp_input(xml, "p", 1e-6, 1e-4, 50, True)) as sim:
        drift, removed, expected = run_ramp(sim, 60, jump)
        assert scalar(sim.syslist[0].ensemble.pext) == pytest.approx(1e-4)
    assert removed == pytest.approx(expected, rel=1e-10)
    assert abs(drift) < 1e-3 * abs(removed)


@pytest.mark.parametrize("barostat", ["isotropic", "flexible"])
def test_temperature_ramp_with_a_barostat(simulation, barostat):
    """With a barostat, other terms of the conserved quantity depend on the
    temperature (the Jacobian of the volume, and the kinetic energy of the
    cell through its mass): their changes are removed as well."""

    xml = pressure_input(barostat, nbeads=2)
    with simulation(ramp_input(xml, "t", 0.1, 0.4, 50, True)) as sim:
        drift, removed, _ = run_ramp(sim, 60)
    assert abs(removed) > 1.0
    assert abs(drift) < 1e-3 * abs(removed)
