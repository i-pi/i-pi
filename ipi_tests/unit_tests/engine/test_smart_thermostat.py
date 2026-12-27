"""Tests of the smart thermostat, a GLE with a drift matrix from a library."""

# This file is part of i-PI.
# See the "licenses" directory for full license information.

import numpy as np
import pytest

from ipi.engine.thermostats import ThermoGLE, ThermoSmart
from ipi.inputs.thermostats import InputThermo
from ipi.utils.array_backend import to_numpy
from ipi.utils.io.inputs.io_xml import xml_parse_string
from ipi.scripting import forcefield_xml, motion_nvt_xml, simulation_xml
from ipi.utils.tools import get_gle_matrices
from ipi.utils.smartgle import (
    SMART_GLE_MAX_N,
    SMART_GLE_RANGE,
    smart_gle_A,
    smart_gle_n,
)


def fetch_thermostat(xml):
    """Builds the thermostat described by a <thermostat> tag."""
    input_thermo = InputThermo()
    input_thermo.parse(xml_parse_string(xml).fields[0][1])
    return input_thermo.fetch()


@pytest.mark.parametrize("n_gle", range(SMART_GLE_MAX_N + 1))
def test_library_matrix(n_gle):
    """Each matrix defines a stable GLE that samples the canonical ensemble."""
    A = smart_gle_A(2 * np.pi, n_gle)
    assert A.shape == (n_gle + 1, n_gle + 1)
    assert np.linalg.eigvals(A).real.min() > 0
    # the diffusion matrix B B^T = A + A^T must be positive semi-definite
    eigenvalues = np.linalg.eigvalsh(A + A.T)
    assert eigenvalues.min() > -1e-12 * eigenvalues.max()
    np.testing.assert_allclose(smart_gle_A(0.5, n_gle), 4 * np.pi * A)


def test_white_noise_limit():
    """Without additional momenta the friction is 2 pi/target_timescale."""
    np.testing.assert_allclose(smart_gle_A(4.0, 0), [[np.pi / 2]])


def test_smart_input():
    """mode='smart' creates a thermostat with the matrix of the library."""
    thermostat = fetch_thermostat(
        "<thermostat mode='smart'> <target_timescale units='femtosecond'> 100 "
        "</target_timescale> <n_gle> 3 </n_gle> </thermostat>"
    )
    assert type(thermostat) is ThermoSmart
    femtosecond = 41.341374575751
    np.testing.assert_allclose(
        to_numpy(thermostat.A), smart_gle_A(100 * femtosecond, 3), rtol=1e-7
    )


@pytest.mark.parametrize(
    "fields",
    [
        "<n_gle> 3 </n_gle>",
        "<target_timescale> 10 </target_timescale> <n_gle> 10 </n_gle>",
        "<target_timescale> 10 </target_timescale> <n_gle> -2 </n_gle>",
    ],
)
def test_invalid_input(fields):
    """The time scale must be positive and the matrix must be in the library."""
    with pytest.raises(ValueError):
        fetch_thermostat(f"<thermostat mode='smart'> {fields} </thermostat>")


def test_stiff_matrix_propagator():
    """The propagator of the widest matrix is finite and contracting also for
    a time step that is not small compared with the target time scale."""
    thermostat = ThermoGLE(A=smart_gle_A(20.0, SMART_GLE_MAX_N), temp=1.0, dt=1.0)
    T = to_numpy(thermostat.T)
    assert np.isfinite(T).all() and np.linalg.norm(T, 2) <= 1 + 1e-9
    assert np.isfinite(to_numpy(thermostat.S)).all()


@pytest.mark.parametrize(
    "timescale, timestep, n_gle",
    [
        (10000.0, 0.5, 5),
        (1000.0, 0.5, 3),
        (100.0, 0.5, 1),
        (20.0, 0.5, 0),
        (1.0, 1.0, 0),
    ],
)
def test_automatic_n_gle(timescale, timestep, n_gle):
    """The largest matrix whose range stops before a period of 10 time steps."""
    assert smart_gle_n(timescale, timestep) == n_gle
    assert SMART_GLE_RANGE[n_gle] <= max(np.log10(timescale / (10 * timestep)), 0.65)


def test_n_gle_follows_time_step():
    thermostat = ThermoSmart(target_timescale=10000.0, dt=0.5)
    assert thermostat.ns == 5
    np.testing.assert_allclose(to_numpy(thermostat.A), smart_gle_A(10000.0, 5))
    assert to_numpy(thermostat.C).shape == (6, 6)
    thermostat.dt = 5.0
    assert thermostat.ns == 3 and to_numpy(thermostat.T).shape == (4, 4)
    # an explicit value is not changed
    for n_gle in [7, 0]:
        thermostat.n_gle = n_gle
        assert thermostat.ns == n_gle


def test_smart_simulation(simulation):
    """The matrix is chosen with the time step of the thermostat, the momenta
    follow a change of the time step, and a restart keeps the parameters."""
    ase = pytest.importorskip("ase")
    atoms = ase.Atoms("H2", positions=[[0, 0, 0], [1, 0, 0]], cell=5 * np.eye(3))
    xml = simulation_xml(
        structures=atoms,
        forcefield=forcefield_xml(
            name="harmonic", mode="direct", pes="harmonic", parameters="{k1:1e-3}"
        ),
        motion=motion_nvt_xml(timestep=1.0 * ase.units.fs, fixcom=False),
        temperature=300,
    )
    with simulation(xml) as sim:
        thermostat = sim.syslist[0].motion.thermostat
        assert type(thermostat) is ThermoSmart and thermostat.ns == 5
        sim.run(2)
        assert to_numpy(thermostat.s).shape == (6, 6)
        sim.syslist[0].motion.dt = sim.syslist[0].motion.dt * 10
        sim.run(2)
        assert thermostat.ns == 3 and to_numpy(thermostat.s).shape == (4, 6)
        restart = open("RESTART").read()
    assert "mode='smart'" in restart and "<n_gle>" not in restart
    with simulation(restart) as sim:
        thermostat = sim.syslist[0].motion.thermostat
        assert type(thermostat) is ThermoSmart and thermostat.n_gle == -1
        sim.run(1)
        assert to_numpy(thermostat.s).shape == (4, 6)


def test_get_gle_matrices(tmp_path, monkeypatch):
    """The matrices read from an input are those used in the simulation, that
    depend on the time step of the thermostat (half a time step for OBABO)."""
    ase = pytest.importorskip("ase")
    monkeypatch.chdir(tmp_path)
    atoms = ase.Atoms("H2", positions=[[0, 0, 0], [1, 0, 0]], cell=5 * np.eye(3))
    xml = simulation_xml(
        structures=atoms,
        forcefield=forcefield_xml(name="dummy", mode="direct", pes="dummy"),
        motion=motion_nvt_xml(timestep=4.0 * ase.units.fs),
        temperature=300,
    )
    (tmp_path / "input.xml").write_text(xml)
    A, C, D = get_gle_matrices("input.xml")
    femtosecond = 41.341374575751
    assert smart_gle_n(1e4 * femtosecond, 2 * femtosecond) == 4
    np.testing.assert_allclose(A, smart_gle_A(1e4 * femtosecond, 4), rtol=1e-7)
    np.testing.assert_allclose(C, np.eye(5))
    np.testing.assert_allclose(D, A + A.T)
