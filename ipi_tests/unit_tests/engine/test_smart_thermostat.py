"""Tests of the smart thermostat, a GLE with a drift matrix from a library."""

# This file is part of i-PI.
# See the "licenses" directory for full license information.

import numpy as np
import pytest

from ipi.engine.atoms import Atoms
from ipi.engine.thermostats import ThermoGLE, ThermoSmart
from ipi.inputs.thermostats import InputThermo
from ipi.utils.array_backend import to_numpy
from ipi.utils.io.inputs.io_xml import xml_parse_string
from ipi.utils.messages import verbosity, VERB_LOW
from ipi.utils.prng import Random
from ipi.utils.units import unit_to_internal
from ipi.scripting import forcefield_xml, motion_nvt_xml, simulation_xml
from ipi.utils.tools import get_gle_matrices
from ipi.utils.smartgle import (
    SMART_GLE_MAX_RANGE,
    smart_gle_A,
    smart_gle_range,
)

FEMTOSECOND = unit_to_internal("time", "femtosecond", 1.0)


def fetch_thermostat(xml):
    """Builds the thermostat described by a <thermostat> tag."""
    input_thermo = InputThermo()
    input_thermo.parse(xml_parse_string(xml).fields[0][1])
    return input_thermo.fetch()


@pytest.mark.parametrize("target_range", range(SMART_GLE_MAX_RANGE + 1))
def test_library_matrix(target_range):
    """Each matrix defines a stable GLE that samples the canonical ensemble."""
    A = smart_gle_A(2 * np.pi, target_range)
    assert A.shape[0] == A.shape[1]
    assert np.linalg.eigvals(A).real.min() > 0
    # the diffusion matrix B B^T = A + A^T must be positive semi-definite
    eigenvalues = np.linalg.eigvalsh(A + A.T)
    assert eigenvalues.min() > -1e-12 * eigenvalues.max()
    np.testing.assert_allclose(smart_gle_A(0.5, target_range), 4 * np.pi * A)


@pytest.mark.parametrize("target_range", [0, 1])
def test_white_noise_limit(target_range):
    """The narrowest ranges have no additional momenta, and friction
    2 pi/target_timescale."""
    np.testing.assert_allclose(smart_gle_A(4.0, target_range), [[np.pi / 2]])


def test_smart_input():
    """mode='smart' creates a thermostat with the matrix of the library."""
    thermostat = fetch_thermostat(
        "<thermostat mode='smart'> <target_timescale units='femtosecond'> 100 "
        "</target_timescale> <target_range> 3 </target_range> </thermostat>"
    )
    assert type(thermostat) is ThermoSmart
    np.testing.assert_allclose(
        to_numpy(thermostat.A), smart_gle_A(100 * FEMTOSECOND, 3), rtol=1e-7
    )


@pytest.mark.parametrize(
    "fields",
    [
        "<target_range> 3 </target_range>",
        "<target_timescale> 10 </target_timescale> <target_range> 16 </target_range>",
        "<target_timescale> 10 </target_timescale> <target_range> -2 </target_range>",
    ],
)
def test_invalid_input(fields):
    """The time scale must be positive and the matrix must be in the library."""
    with pytest.raises(ValueError):
        fetch_thermostat(f"<thermostat mode='smart'> {fields} </thermostat>")


def test_stiff_matrix_propagator():
    """The propagator of the widest matrix is finite and contracting also for
    a time step that is not small compared with the target time scale."""
    thermostat = ThermoGLE(A=smart_gle_A(20.0, SMART_GLE_MAX_RANGE), temp=1.0, dt=1.0)
    T = to_numpy(thermostat.T)
    assert np.isfinite(T).all() and np.linalg.norm(T, 2) <= 1 + 1e-9
    assert np.isfinite(to_numpy(thermostat.S)).all()


@pytest.mark.parametrize(
    "timescale, timestep, target_range",
    [
        (1e10, 0.5, 15),
        (10000.0, 0.5, 6),
        (1000.0, 0.5, 4),
        (100.0, 0.5, 2),
        (20.0, 0.5, 1),
        (1.0, 1.0, 0),
    ],
)
def test_automatic_range(timescale, timestep, target_range):
    """The widest range that stops before a period of 10 time steps."""
    assert smart_gle_range(timescale, timestep) == target_range
    if 0 < target_range < SMART_GLE_MAX_RANGE:
        fastest = timescale / 10 ** (0.5 * target_range)
        assert 10 * timestep <= fastest < 10**0.5 * 10 * timestep


def test_range_follows_time_step():
    """The automatic range, and the sizes of the matrices, follow the time
    step; a range that is given does not."""
    thermostat = ThermoSmart(target_timescale=10000.0, dt=0.5)
    np.testing.assert_allclose(to_numpy(thermostat.A), smart_gle_A(10000.0, 6))
    assert to_numpy(thermostat.C).shape == (thermostat.ns + 1,) * 2
    thermostat.dt = 5.0
    np.testing.assert_allclose(to_numpy(thermostat.A), smart_gle_A(10000.0, 4))
    assert to_numpy(thermostat.T).shape == (thermostat.ns + 1,) * 2
    # an explicit value is not changed
    for target_range in [12, 0]:
        thermostat.target_range = target_range
        np.testing.assert_allclose(
            to_numpy(thermostat.A), smart_gle_A(10000.0, target_range)
        )


@pytest.mark.parametrize("arguments", [(-1.0, 1.0), (0.0, 1.0), (1.0, 0.0)])
def test_range_needs_positive_times(arguments):
    with pytest.raises(ValueError):
        smart_gle_range(*arguments)
    with pytest.raises(ValueError):
        ThermoSmart(target_timescale=arguments[0], dt=arguments[1]).A


def test_wide_range_warning(capsys, monkeypatch):
    """A range that is given is used also when it is wider than the automatic
    one, with a warning that names the latter."""
    monkeypatch.setitem(verbosity.__dict__, "level", VERB_LOW)
    thermostat = ThermoSmart(target_timescale=10000.0, dt=0.5, target_range=9)
    np.testing.assert_allclose(to_numpy(thermostat.A), smart_gle_A(10000.0, 9))
    assert "target_range=6 is the largest" in capsys.readouterr().out
    thermostat.target_range = 6
    thermostat.A
    assert "largest" not in capsys.readouterr().out


def bound_thermostat(**options):
    """A smart thermostat bound to two atoms, as before the integrator sets
    its time step."""
    atoms = Atoms(2)
    atoms.m_[:] = [2, 5]
    thermostat = ThermoSmart(temp=1e-3, target_timescale=10000.0, **options)
    thermostat.bind(atoms=atoms, prng=Random(seed=19), fixdof=0)
    return thermostat


@pytest.mark.parametrize(
    "natoms, tau_svr, active, tau",
    [
        (3, -1.0, False, 5.0),
        (4, -1.0, True, 5.0),
        (4, 0.0, False, 5.0),
        (1, 30.0, True, 30.0),
    ],
)
def test_velocity_rescaling(natoms, tau_svr, active, tau):
    """A velocity rescaling thermostat follows the GLE: by default with a
    time scale of ten time steps and with at least 10 degrees of freedom. The
    energy it exchanges is counted with that of the GLE."""
    atoms = Atoms(natoms)
    atoms.m_[:] = 2.0
    atoms.p_[:] = np.linspace(-0.5, 0.5, 3 * natoms)
    options = dict(temp=1e-3, dt=0.5, target_timescale=10000.0, ethermo=1.25)
    thermostats = []
    for value in [tau_svr, 0.0]:
        thermostat = ThermoSmart(tau_svr=value, **options)
        thermostat.bind(atoms=atoms, prng=Random(seed=19), fixdof=0)
        thermostats.append(thermostat)
    thermostat, reference = thermostats
    np.testing.assert_allclose(thermostat._svr.tau, tau)
    np.testing.assert_allclose(thermostat._svr.temp, 1e-3)
    momenta = to_numpy(atoms.p).copy()
    original = 0.5 * float((momenta**2 / to_numpy(atoms.m3)).sum())
    thermostat.step()
    rescaled = to_numpy(atoms.p).copy()
    kinetic = 0.5 * float((rescaled**2 / to_numpy(atoms.m3)).sum())
    assert kinetic + thermostat.ethermo == pytest.approx(original + 1.25, rel=1e-12)
    # the same GLE step, without the rescaling
    atoms.p_[:] = momenta
    reference.step()
    assert np.allclose(rescaled, to_numpy(atoms.p)) != active
    thermostat.dt = 2.0
    np.testing.assert_allclose(thermostat._svr.tau, tau * 4 if tau_svr <= 0 else tau)


def test_input_momenta():
    """The momenta of the input are used if they have the shape that matches
    the time step, also if they are read before it is set, and are drawn
    again otherwise."""
    ns = len(smart_gle_A(1.0, 4)) - 1
    s = np.arange((ns + 1) * 6, dtype=float).reshape(ns + 1, 6)
    thermostat = bound_thermostat(s=s)
    assert to_numpy(thermostat.s).shape == (len(smart_gle_A(1.0, 6)), 6)
    thermostat.dt = 5.0
    np.testing.assert_allclose(to_numpy(thermostat.s), s)
    thermostat.dt = 1.0
    assert to_numpy(thermostat.s).shape == (len(smart_gle_A(1.0, 6)), 6)
    thermostat.dt = 5.0
    assert not np.allclose(to_numpy(thermostat.s), s)


@pytest.mark.parametrize("splitting, steps", [("obabo", 0.5), ("baoab", 1.0)])
def test_thermostat_time_step(simulation, splitting, steps):
    """The range follows the time step of the thermostat, that depends on the
    splitting, also for the thermostats inside a multi thermostat, and a range
    that is given is kept in the restart."""
    ase = pytest.importorskip("ase")
    atoms = ase.Atoms("H2", positions=[[0, 0, 0], [1, 0, 0]], cell=5 * np.eye(3))
    smart = "<thermostat mode='smart'> <target_timescale units='femtosecond'> %s </target_timescale> %s </thermostat>"
    xml = simulation_xml(
        structures=atoms,
        forcefield=forcefield_xml(
            name="harmonic", mode="direct", pes="harmonic", parameters="{k1:1e-3}"
        ),
        motion=motion_nvt_xml(
            timestep=1.0 * ase.units.fs,
            thermostat="<thermostat mode='multi'> %s %s </thermostat>"
            % (
                smart % (2000, ""),
                smart
                % (
                    100,
                    "<target_range> 2 </target_range>"
                    " <tau_svr units='femtosecond'> 50 </tau_svr>",
                ),
            ),
            fixcom=False,
        ),
        temperature=300,
    ).replace('<dynamics mode="nvt">', f'<dynamics mode="nvt" splitting="{splitting}">')
    assert splitting in xml
    with simulation(xml) as sim:
        sim.run(2)
        automatic, given = sim.syslist[0].motion.thermostat.tlist
        np.testing.assert_allclose(automatic.dt, steps * FEMTOSECOND)
        expected = smart_gle_range(2000.0, steps)
        np.testing.assert_allclose(
            to_numpy(automatic.A), smart_gle_A(2000 * FEMTOSECOND, expected), rtol=1e-7
        )
        assert to_numpy(automatic.s).shape == (automatic.ns + 1, 6)
        np.testing.assert_allclose(
            to_numpy(given.A), smart_gle_A(100 * FEMTOSECOND, 2), rtol=1e-7
        )
        restart = open("RESTART").read()
    assert restart.count("<target_range>") == 1
    with simulation(restart) as sim:
        automatic, given = sim.syslist[0].motion.thermostat.tlist
        assert automatic.target_range == -1 and given.target_range == 2
        assert automatic.tau_svr == -1
        np.testing.assert_allclose(given.tau_svr, 50 * FEMTOSECOND)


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
        assert type(thermostat) is ThermoSmart
        ns = len(smart_gle_A(1.0, 6)) - 1
        assert thermostat.ns == ns
        sim.run(2)
        assert to_numpy(thermostat.s).shape == (ns + 1, 6)
        sim.syslist[0].motion.dt = sim.syslist[0].motion.dt * 10
        sim.run(2)
        assert len(smart_gle_A(1.0, 4)) - 1 < ns
        ns = len(smart_gle_A(1.0, 4)) - 1
        assert thermostat.ns == ns and to_numpy(thermostat.s).shape == (ns + 1, 6)
        restart = open("RESTART").read()
    assert "mode='smart'" in restart and "<target_range>" not in restart
    with simulation(restart) as sim:
        thermostat = sim.syslist[0].motion.thermostat
        assert type(thermostat) is ThermoSmart and thermostat.target_range == -1
        sim.run(1)
        assert to_numpy(thermostat.s).shape == (ns + 1, 6)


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
    assert smart_gle_range(1e4 * FEMTOSECOND, 2 * FEMTOSECOND) == 5
    np.testing.assert_allclose(A, smart_gle_A(1e4 * FEMTOSECOND, 5), rtol=1e-7)
    np.testing.assert_allclose(C, np.eye(len(A)))
    np.testing.assert_allclose(D, A + A.T)
