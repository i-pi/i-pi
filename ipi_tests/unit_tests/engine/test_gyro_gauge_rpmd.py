"""Gyro-gauge RPMD: dynamics, conserved quantities and input of the gauge fields on
the normal modes."""

# This file is part of i-PI.
# i-PI Copyright (C) 2014-2026 i-PI developers
# See the "licenses" directory for full license information.

import xml.etree.ElementTree as ET

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from scipy.linalg import expm, sqrtm

from ipi.utils.array_backend import to_numpy, xp
from ipi.utils.nmtransform import mk_nm_matrix
from ipi_tests import test_tools
from ipi_tests.unit_tests.engine.inputs import (
    PrescribedPolynomial,
    harmonic_input,
    motion_input,
)

MASSES = np.repeat([2.0, 3.0], 3)
TEMPERATURE = 0.2


def gauge_input(
    nbeads, style=None, fields=(), timestep=0.1, extra="", thermostat=None, **attribs
):
    """Two atoms in a harmonic trap at temperature 0.2 (atomic units), with
    gauge fields if `style` is given."""

    root = ET.fromstring(harmonic_input(nbeads, thermostat, timestep=timestep))
    temperature = root.find("system/ensemble/temperature")
    temperature.attrib.clear()
    temperature.text = str(TEMPERATURE)
    gauge = "" if style is None else f"<gauge style='{style}'>{list(fields)}</gauge>"
    normal = ET.fromstring(f"<normal_modes>{gauge}{extra}</normal_modes>")
    normal.attrib.update(attribs)
    root.find("system").append(normal)
    return ET.tostring(root, encoding="unicode")


def ring_polymer(nbeads, fields):
    """The frequencies of the modes, and the matrix G of the gauge force
    dp/dt = 2 G p, for the fields of the pairs (k, nbeads-k)."""

    omega = 2 * nbeads * TEMPERATURE * np.sin(np.arange(nbeads) * np.pi / nbeads)
    gyro = np.zeros((nbeads, nbeads))
    for k, field in enumerate(fields, start=1):
        gyro[k, nbeads - k] = field
        gyro[nbeads - k, k] = -field
    return omega, gyro


def set_random_path(system, seed=3):
    """Sets and returns random positions and momenta of the beads."""

    rng = np.random.default_rng(seed)
    q, p = rng.normal(size=(2, system.beads.nbeads, 6))
    system.beads.q_[:] = xp.asarray(q)
    system.beads.p_[:] = xp.asarray(p)
    return q, p


def bead_path(system):
    return np.stack([to_numpy(system.beads.q), to_numpy(system.beads.p)])


@pytest.mark.parametrize("propagator", ["exact", "cayley"])
@pytest.mark.parametrize("transform", ["matrix", "fft"])
@pytest.mark.parametrize(
    "nbeads,style,values,fields",
    [
        (3, "uniform", [0.7], [0.7]),
        (5, "uniform", [0.7], [0.7, 1.4]),
        (6, "uniform", [-0.7], [-0.7, -1.4]),
        (8, "manual", [0.0, 2.5, -0.3], [0.0, 2.5, -0.3]),
    ],
)
def test_free_step_solves_the_equations_of_motion(
    simulation, propagator, transform, nbeads, style, values, fields
):
    """The free step is the exact solution of the linear equations of motion of
    the modes, also for the modes without field, and leaves the centroid to the
    integrator. With the Cayley propagator, two steps are the Cayley transform
    of the motion over both"""

    settings = {"transform": transform, "propagator": propagator}
    with simulation(gauge_input(nbeads, style, values, **settings)) as sim:
        system = sim.syslist[0]
        nm = system.nm
        set_random_path(system)
        qnm, pnm = to_numpy(nm.qnm).copy(), to_numpy(nm.pnm).copy()
        nm.free_qstep()
        new_qnm, new_pnm = to_numpy(nm.qnm), to_numpy(nm.pnm)
        omega, gyro = ring_polymer(nbeads, fields)
        for i, mass in enumerate(MASSES):
            generator = np.block(
                [
                    [2 * gyro, -mass * np.diag(omega**2)],
                    [np.eye(nbeads) / mass, np.zeros((nbeads, nbeads))],
                ]
            )
            generator *= float(nm.dt)
            if propagator == "exact":
                step = expm(generator)
            else:
                one = np.eye(2 * nbeads)
                step = sqrtm(np.linalg.solve(one - generator, one + generator))
            state = step @ np.concatenate([pnm[:, i], qnm[:, i]])
            np.testing.assert_allclose(
                new_pnm[1:, i], state[1:nbeads], rtol=0, atol=1e-12
            )
            np.testing.assert_allclose(
                new_qnm[1:, i], state[nbeads + 1 :], rtol=0, atol=1e-12
            )
        np.testing.assert_array_equal(new_qnm[0], qnm[0])
        np.testing.assert_array_equal(new_pnm[0], pnm[0])


@pytest.mark.parametrize(
    "propagator,steps", [("exact", (20, 40)), ("cayley", (80, 160))]
)
def test_dynamics_of_the_canonical_hamiltonian(simulation, propagator, steps):
    """The trajectories converge, with the square of the time step, to those of
    the Hamiltonian |P - A Q|^2 / 2m + springs + potential of gauge RPMD, whose
    canonical momenta are P = p + A Q"""

    nbeads, fields, total = 5, [0.6, -1.1], 1.6
    quadratic, quartic = np.full(6, 0.25), np.linspace(0.02, 0.07, 6)
    omega, gyro = ring_polymer(nbeads, fields)
    to_modes = mk_nm_matrix(nbeads)

    def slope(time, state):
        q, canonical = state.reshape(2, nbeads, 6)
        velocity = canonical / MASSES + gyro @ q
        beads = to_modes.T @ q
        force = -to_modes @ (2 * quadratic * beads + 4 * quartic * beads**3)
        force -= MASSES * omega[:, None] ** 2 * q
        # minus the gradient of the kinetic energy: A^T v, with A = -m gyro
        return np.concatenate([velocity, force + MASSES * (gyro @ velocity)]).ravel()

    errors = []
    for nsteps in steps:
        xml = gauge_input(
            nbeads, "manual", fields, timestep=total / nsteps, propagator=propagator
        )
        with simulation(xml) as sim:
            system = sim.syslist[0]
            driver = PrescribedPolynomial(quadratic, quartic)
            system.forces.ff["harmonic"].driver = driver
            q, p = set_random_path(system)
            q, p = to_modes @ q, to_modes @ p
            sim.run(steps=nsteps, write_outputs=False)
            final = np.stack([to_numpy(system.nm.qnm), to_numpy(system.nm.pnm)])
        start = np.concatenate([q, p - MASSES * (gyro @ q)]).ravel()
        solution = solve_ivp(slope, (0, total), start, "DOP853", rtol=1e-12, atol=1e-12)
        q, canonical = solution.y[:, -1].reshape(2, nbeads, 6)
        exact = np.stack([q, canonical + MASSES * (gyro @ q)])
        errors.append(np.abs(final - exact).max())
    assert errors[1] < 0.01
    assert errors[0] / errors[1] == pytest.approx(4, rel=0.1)


@pytest.mark.parametrize("propagator", ["exact", "cayley"])
def test_energy_is_conserved(simulation, propagator):
    """The field does no work: the energy of the free ring polymer is constant,
    and so is the usual conserved quantity, that has no terms from the field"""

    fields = [0.4, 3.0, -1.0]
    with simulation(gauge_input(8, "manual", fields, propagator=propagator)) as sim:
        system = sim.syslist[0]
        nm = system.nm
        set_random_path(system)
        energy = float(nm.kin + nm.vspring)
        kinetic = float(nm.kin)
        for _ in range(5000):
            nm.free_qstep()
        assert float(nm.kin + nm.vspring) == pytest.approx(energy, rel=1e-11)
        assert abs(float(nm.kin) - kinetic) > 0.01 * energy

    drifts = []
    for timestep in (0.02, 0.01):
        xml = gauge_input(8, "manual", fields, timestep=timestep, propagator=propagator)
        with simulation(xml) as sim:
            set_random_path(sim.syslist[0])
            start = float(sim.properties("conserved"))
            sim.run(steps=round(2 / timestep), write_outputs=False)
            drifts.append(abs(float(sim.properties("conserved")) - start))
    assert drifts[0] / drifts[1] == pytest.approx(4, rel=0.2)


def test_cayley_propagator_is_stable_with_strong_fields(simulation):
    """When a pair makes half a turn per time step, the kicks of the potential
    add up and the exact propagator is unstable, but the Cayley one is not"""

    omega, _ = ring_polymer(5, [])
    # for a time step of 1
    field = float(np.sqrt((np.pi - 0.04) ** 2 - omega[1] ** 2))
    growth = {}
    for propagator in ("exact", "cayley"):
        xml = gauge_input(
            5, "manual", [field, 0.0], timestep=1.0, propagator=propagator
        )
        with simulation(xml) as sim:
            set_random_path(sim.syslist[0])
            energies = [float(sim.properties("conserved"))]
            for _ in range(30):
                sim.run(steps=10, write_outputs=False)
                energies.append(float(sim.properties("conserved")))
            growth[propagator] = max(energies) / energies[0]
    assert growth["exact"] > 1e3
    assert growth["cayley"] < 1.5


@pytest.mark.parametrize("transform", ["matrix", "fft"])
def test_reversing_the_beads_reverses_the_field(simulation, transform):
    """Beads in reverse order with the opposite field follow the same path, for
    any potential: the overall sign of the fields has no effect on averages"""

    reverse = -np.arange(6) % 6
    paths = []
    for field, order in ((0.8, np.arange(6)), (-0.8, reverse)):
        xml = gauge_input(6, "uniform", [field], transform=transform)
        with simulation(xml) as sim:
            system = sim.syslist[0]
            driver = PrescribedPolynomial(np.full(6, 0.25), np.full(6, 0.05))
            system.forces.ff["harmonic"].driver = driver
            q, p = set_random_path(system)
            system.beads.q_[:] = xp.asarray(q[order])
            system.beads.p_[:] = xp.asarray(p[order])
            sim.run(steps=30, write_outputs=False)
            paths.append(bead_path(system)[:, order])
    np.testing.assert_allclose(paths[1], paths[0], rtol=0, atol=1e-11)


def test_null_fields_leave_the_trajectory_unchanged(simulation):
    """Fields that are all zero give exactly the results without fields, and
    the fields of the input change them"""

    paths = []
    for style, values in [
        (None, []),
        ("uniform", [0.0]),
        ("manual", [0.0, 0.0, 0.0]),
        ("manual", [0.0, 0.5, 0.0]),
    ]:
        with simulation(gauge_input(8, style, values, thermostat="pile_l")) as sim:
            sim.run(steps=5, write_outputs=False)
            paths.append(bead_path(sim.syslist[0]))
    np.testing.assert_array_equal(paths[1], paths[0])
    np.testing.assert_array_equal(paths[2], paths[0])
    assert np.abs(paths[3] - paths[0]).max() > 1e-3


def test_field_switched_during_a_run(simulation):
    """A field can be changed between steps, without shifting the momenta"""

    with simulation(gauge_input(6, "uniform", [0.5])) as sim:
        system = sim.syslist[0]
        set_random_path(system)
        sim.run(steps=2, write_outputs=False)
        system.nm.gauge = np.array([0.0])
        sim.run(steps=2, write_outputs=False)
        before = bead_path(system)
        system.nm.gauge = np.array([0.8])
        np.testing.assert_array_equal(bead_path(system), before)
        sim.run(steps=2, write_outputs=False)
        switched = bead_path(system)
    with simulation(gauge_input(6, "uniform", [0.8])) as sim:
        system = sim.syslist[0]
        system.beads.q_[:], system.beads.p_[:] = map(xp.asarray, before)
        sim.run(steps=2, write_outputs=False)
        np.testing.assert_allclose(bead_path(system), switched, rtol=0, atol=1e-13)


def test_changes_during_a_run_reach_the_propagator(simulation):
    """The propagator follows the time step and the temperature, and refuses
    settings that do not support a field"""

    with simulation(gauge_input(6, "uniform", [0.5])) as sim:
        system = sim.syslist[0]
        nm = system.nm
        nm.free_qstep()
        system.motion.dt = 0.05
        assert nm.prop_pq_.tainted() and nm.prop_gauge_.tainted()
        nm.free_qstep()
        system.ensemble.temp = 0.4
        assert nm.prop_pq_.tainted() and nm.prop_gauge_.tainted()
        nm.free_qstep()
        nm.propagator = "cayley"
        assert nm.prop_pq_.tainted() and nm.prop_gauge_.tainted()
        nm.free_qstep()
        nm.propagator = "bab"
        with pytest.raises(ValueError, match="exact or the Cayley"):
            nm.free_qstep()


def test_planetary_motion_samples_without_fields(simulation):
    """The planetary model copies the normal modes to sample averages, which do
    not depend on the fields, with frequencies that do not support them"""

    if test_tools.ipi_backend == "jax":
        pytest.skip("the planetary motion does not support JAX")
    planetary = ET.fromstring(
        "<planetary mode='md'><timestep>0.02</timestep><nsamples>2</nsamples>"
        "<stride>1</stride><screen>0.0</screen></planetary>"
    )
    root = motion_input("planetary", planetary, nbeads=6)
    modes = ET.fromstring("<normal_modes><gauge>[0.01]</gauge></normal_modes>")
    root.find("system").append(modes)
    with simulation(ET.tostring(root, encoding="unicode")) as sim:
        sim.run(steps=2, write_outputs=False)
        system = sim.syslist[0]
        assert system.nm.has_gauge() and not system.motion.dnm.has_gauge()


@pytest.mark.parametrize("style,values", [("uniform", [0.4]), ("manual", [0.4, -1.3])])
def test_restart_and_copy_keep_the_fields(restart_states, style, values):
    """Interrupted runs continue with the same fields"""

    def snapshot(sim):
        nm = sim.syslist[0].nm
        copied = nm.copy()
        for modes in (nm, copied):
            assert modes.gauge_mode == style
            np.testing.assert_allclose(modes.gauge, values, rtol=1e-14)
        return bead_path(sim.syslist[0])

    continuous, restarted = restart_states(gauge_input(6, style, values), snapshot)
    np.testing.assert_allclose(restarted, continuous, rtol=0, atol=1e-13)


def test_fields_are_angular_frequencies(simulation):
    """Fields and ring-polymer frequencies use the same units, and a field
    without style is uniform"""

    xml = gauge_input(6, "uniform", [1000.0])
    xml = xml.replace('style="uniform"', "units='inversecm'")
    with simulation(xml) as sim:
        gammak = to_numpy(sim.syslist[0].nm.gammak)
    # 1000 cm^-1 is an energy of 1/219.4746 hartree, for hbar = 1
    expected = np.array([0, 1, 2, 0, -2, -1]) * 1000 / 219474.63
    np.testing.assert_allclose(gammak, expected, rtol=1e-6)


@pytest.mark.parametrize(
    "nbeads,style,values,extra,attribs,message",
    [
        (6, "uniform", [1.0, 2.0], "", {}, "single value"),
        (6, "manual", [1.0], "", {}, "require 2 values"),
        (7, "manual", [1.0, 2.0], "", {}, "require 3 values"),
        (6, "uniform", [1.0], "", {"propagator": "bab"}, "exact or the Cayley"),
        (6, "uniform", [1.0], "<open_paths>[0]</open_paths>", {}, "open paths"),
        (6, "uniform", [1.0], "<bosons>[0]</bosons>", {}, "bosons"),
        (
            6,
            "uniform",
            [1.0],
            "<frequencies style='pa-cmd'>[0.02]</frequencies>",
            {},
            "'pa-cmd'",
        ),
    ],
)
def test_unsupported_fields_are_refused(
    simulation, nbeads, style, values, extra, attribs, message
):
    with pytest.raises(ValueError, match=message):
        with simulation(gauge_input(nbeads, style, values, extra=extra, **attribs)):
            pass
