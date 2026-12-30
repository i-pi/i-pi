"""A multi motion has the constraints of the motions that move the atoms."""

import xml.etree.ElementTree as ET

import numpy as np
import pytest

from ipi.utils.array_backend import to_numpy
from ipi_tests.unit_tests.engine.inputs import harmonic_input

RAMPS = {
    "t_ramp": "<t_ramp><t_start>1e-3</t_start><t_end>1e-3</t_end><total_steps>4</total_steps></t_ramp>",
    "p_ramp": "<p_ramp><p_start>1e-6</p_start><p_end>1e-6</p_end><total_steps>4</total_steps></p_ramp>",
    "ham_ramp": "<ham_ramp><h_start>[1]</h_start><h_end>[1]</h_end><total_steps>4</total_steps></ham_ramp>",
}
CONSTRAINTS = {
    "none": {"fixcom": "False"},
    "fixcom": {"fixcom": "True"},
    "fixatoms": {"fixcom": "False", "fixatoms": "[1]"},
    "nvt-cc": {"fixcom": "False"},
    "nvt-cc, fixatoms": {"fixcom": "False", "fixatoms": "[1]"},
}


def constrained_input(constraint, others=()):
    """Path-integral dynamics with a constraint, alone or in a multi motion
    with `others`, a list of modes."""

    root = ET.fromstring(harmonic_input(nbeads=4, thermostat="pile_l"))
    temperature = root.find("system/ensemble/temperature")
    temperature.attrib.clear()
    temperature.text = "1e-3"
    system = root.find("system")
    motion = system.find("motion")
    motion.remove(motion.find("fixcom"))
    for key, value in CONSTRAINTS[constraint].items():
        ET.SubElement(motion, key).text = value
    if "nvt-cc" in constraint:
        motion.find("dynamics").set("mode", "nvt-cc")
    if others:
        system.remove(motion)
        multi = ET.SubElement(system, "motion", mode="multi")
        multi.append(motion)
        for mode in others:
            other = ET.SubElement(multi, "motion", mode=mode)
            if mode in RAMPS:
                other.append(ET.fromstring(RAMPS[mode]))
    return ET.tostring(root, encoding="unicode")


def temperatures(sim):
    """The temperature, of all the modes, of the centroid and of another mode,
    and of the atoms of one kind."""

    properties = sim.syslist[0].properties
    names = ["temperature", "temperature(nm=0)", "temperature(nm=1)", "temperature(O)"]
    return np.array([float(to_numpy(properties[name][0])) for name in names])


@pytest.mark.parametrize("ramps", [["t_ramp"], ["p_ramp"], ["ham_ramp"], list(RAMPS)])
@pytest.mark.parametrize("constraint", CONSTRAINTS)
def test_temperature_with_a_ramp(simulation, constraint, ramps):
    """The temperature accounts for the constraints of the dynamics also if it
    is combined with a ramp, that does not move the atoms."""

    results = []
    for others in ([], ramps):
        with simulation(constrained_input(constraint, others)) as sim:
            sim.run(steps=3, write_outputs=False)
            results.append(temperatures(sim))
    np.testing.assert_allclose(results[1], results[0], rtol=1e-12)


def test_constraints_are_those_of_all_the_motions(simulation):
    """The constraints of a motion are not those of the multi motion if another
    one moves the atoms without them."""

    for others in (["ham_ramp"], ["ham_ramp", "dynamics"]):
        with simulation(constrained_input("fixatoms", others)) as sim:
            motion = sim.syslist[0].motion
            expected = [3, 4, 5] if others == ["ham_ramp"] else []
            assert list(motion.fixatoms_dof) == expected
            assert not motion.fixcom
