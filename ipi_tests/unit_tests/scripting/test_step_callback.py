"""Tests the function that an InteractiveSimulation calls at each step."""

import numpy as np
import pytest

from ipi.scripting import forcefield_xml, motion_nvt_xml, simulation_xml


def test_step_callback(simulation):
    ase = pytest.importorskip("ase")
    atoms = ase.Atoms(
        "H2", positions=[[0, 0, 0], [0.74, 0, 0]], cell=5 * np.eye(3), pbc=True
    )
    xml = simulation_xml(
        structures=atoms,
        forcefield=forcefield_xml(
            name="harmonic", mode="direct", pes="harmonic", parameters="{k1:1e-3}"
        ),
        motion=motion_nvt_xml(timestep=0.5 * ase.units.fs),
        temperature=300,
    )

    calls = []
    with simulation(xml, step_callback=calls.append) as sim:
        # called before the first step, and after each one
        sim.run(3)
        assert len(calls) == 4
        sim.run(2, write_outputs=False)
        assert len(calls) == 6
        assert all(c is sim for c in calls)
