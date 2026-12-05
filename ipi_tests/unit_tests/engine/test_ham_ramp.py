"""A ramp of the Hamiltonian weights (ham_ramp) switches between force components."""

import xml.etree.ElementTree as ET

import numpy as np
import pytest

from ipi.utils.array_backend import to_numpy
from ipi_tests.unit_tests.engine.inputs import harmonic_input

# force constants of the harmonic force components: U_i = 0.5 k_i |q|^2
SPRINGS = np.array([0.5, 1.2, 0.3])


def ramp_input(h_start, h_end, total_steps, ramp_first=False, **options):
    """Harmonic input with one force component for each weight, and a ramp of
    the Hamiltonian weights after (or before) the dynamics."""

    root = ET.fromstring(harmonic_input(**options))
    system = root.find("system")
    for k in range(1, len(h_start)):
        ff = ET.SubElement(root, "ffdirect", name=f"harmonic{k}")
        ET.SubElement(ff, "pes").text = "harmonic"
        ET.SubElement(ff, "parameters").text = f"{{k1: {SPRINGS[k]}}}"
        ET.SubElement(system.find("forces"), "force", forcefield=f"harmonic{k}")
    dynamics = system.find("motion")
    system.remove(dynamics)
    multi = ET.SubElement(system, "motion", mode="multi")
    ramp = ET.SubElement(multi, "motion", mode="ham_ramp")
    options = ET.SubElement(ramp, "ham_ramp")
    ET.SubElement(options, "h_start").text = str(np.asarray(h_start).tolist())
    ET.SubElement(options, "h_end").text = str(np.asarray(h_end).tolist())
    ET.SubElement(options, "total_steps").text = str(total_steps)
    multi.insert(1 if ramp_first else 0, dynamics)
    return ET.tostring(root, encoding="unicode")


def host(x):
    """A numpy copy of an array or scalar of any backend."""
    return np.array(to_numpy(x))


def ramp_work(sim):
    """The work of the ramp, summed over the beads, from the property."""
    system = sim.syslist[0]
    return float(host(system.properties["ham_ramp_work"][0])) * system.beads.nbeads


def test_schedule(simulation):
    """The weights of any number of components move linearly between any two
    sets of values, whatever those of the ensemble, and then stay there."""

    h_start, h_end = np.array([1.0, 0.0, 0.5]), np.array([0.0, 2.0, 0.5])
    with simulation(ramp_input(h_start, h_end, 4)) as sim:
        ensemble = sim.syslist[0].ensemble
        np.testing.assert_array_equal(ensemble.hweights, h_start)
        for step in [1, 2, 3, 4, 4, 4]:
            sim.run(steps=1, write_outputs=False)
            np.testing.assert_allclose(
                ensemble.hweights, h_start + step / 4 * (h_end - h_start), atol=1e-15
            )
            assert sim.syslist[0].properties["hweights_component(1)"][0] == step / 2
        np.testing.assert_array_equal(ensemble.hweights, h_end)
        assert sim.syslist[0].motion.mlist[1].current_step == 4


@pytest.mark.parametrize("nbeads", [1, 4])
def test_weights_scale_forces_and_energy(simulation, nbeads):
    """The forces and the potential with the bias are the sums of those of the
    components times their weight attribute and their Hamiltonian weight."""

    h = np.array([0.3, 1.7])
    xml = ramp_input(h, h, 0, nbeads=nbeads).replace(
        'forcefield="harmonic1"', 'forcefield="harmonic1" weight="0.5"'
    )
    with simulation(xml) as sim:
        s = sim.syslist[0]
        sim.run(steps=3, write_outputs=False)
        q = host(s.beads.q)
        spring = h[0] * SPRINGS[0] + h[1] * 0.5 * SPRINGS[1]
        assert bool(s.ensemble.has_bias)
        np.testing.assert_allclose(
            host(s.forces.f + s.ensemble.bias.f), -spring * q, rtol=1e-12
        )
        np.testing.assert_allclose(
            float(host(s.forces.pot + s.ensemble.bias.pot)),
            0.5 * spring * (q**2).sum(),
            rtol=1e-12,
        )
        # the properties of the forces are those without the Hamiltonian weights
        np.testing.assert_allclose(
            float(host(s.forces.pot)),
            0.5 * (SPRINGS[0] + 0.5 * SPRINGS[1]) * (q**2).sum(),
            rtol=1e-12,
        )


@pytest.mark.parametrize("ramp_first", [False, True])
def test_dynamics_and_work_against_velocity_verlet(simulation, ramp_first):
    """Positions, momenta and work are those of velocity Verlet steps with the
    force constant of each step, with the work done when it changes."""

    h_start, h_end, steps, dt = np.array([1.0, 0.0]), np.array([0.2, 1.5]), 5, 0.02
    xml = ramp_input(h_start, h_end, steps, ramp_first=ramp_first, timestep=dt)
    with simulation(xml) as sim:
        s = sim.syslist[0]
        q, p = host(s.beads.q), host(s.beads.p)
        m = host(s.beads.m3)
        econs = float(host(s.ensemble.econs))
        sim.run(steps=steps + 2, write_outputs=False)

        # the force constant after each change of the weights
        ramp = np.minimum(np.arange(steps + 3) / steps, 1.0)[:, None]
        springs = (h_start + ramp * (h_end - h_start)) @ SPRINGS[:2]
        work = 0.0
        for k in range(steps + 2):
            if ramp_first:
                work += 0.5 * (springs[k + 1] - springs[k]) * (q**2).sum()
            spring = springs[k + 1] if ramp_first else springs[k]
            p = p - 0.5 * dt * spring * q
            q = q + dt * p / m
            p = p - 0.5 * dt * spring * q
            if not ramp_first:
                work += 0.5 * (springs[k + 1] - springs[k]) * (q**2).sum()

        np.testing.assert_allclose(host(s.beads.q), q, rtol=1e-12)
        np.testing.assert_allclose(host(s.beads.p), p, rtol=1e-12)
        assert ramp_work(sim) == pytest.approx(work, rel=1e-10)
        # the work is not in the conserved quantity, which only has the
        # integration error
        assert abs(float(host(s.ensemble.econs)) - econs) < 1e-3 * abs(work)


def test_conserved_quantity_drift_is_second_order(simulation):
    """With path integrals, the conserved quantity changes much less than the
    work, by an integration error that goes as the square of the time step."""

    def drift(steps, dt):
        xml = ramp_input([1.0, 0.0], [0.0, 1.0], steps, nbeads=4, timestep=dt)
        with simulation(xml) as sim:
            s = sim.syslist[0]
            econs = float(host(s.ensemble.econs))
            sim.run(steps=steps, write_outputs=False)
            return abs(float(host(s.ensemble.econs)) - econs), abs(ramp_work(sim))

    coarse, work = drift(100, 0.02)
    fine, _ = drift(200, 0.01)
    assert coarse < 1e-2 * work
    assert coarse / fine == pytest.approx(4.0, rel=0.1)


@pytest.mark.parametrize("thermostat", [None, "pile_l"])
def test_ramp_restart(restart_states, thermostat):
    """A restart in the middle of a ramp continues it, with the same work."""

    xml = ramp_input([1.0, 0.0], [0.0, 1.0], 5, nbeads=4, thermostat=thermostat)

    def snapshot(sim):
        s = sim.syslist[0]
        values = [s.beads.q, s.beads.p, s.ensemble.hweights, s.ensemble.econs]
        return [host(v) for v in values] + [ramp_work(sim)]

    expected, actual = restart_states(xml, snapshot, steps=(2, 4))
    for a, b in zip(actual, expected):
        np.testing.assert_allclose(a, b, rtol=1e-10, atol=1e-12)
    np.testing.assert_array_equal(actual[2], [0.0, 1.0])
    assert actual[4] != 0


def test_weights_must_match_force_components(simulation):
    with pytest.raises(ValueError, match="one weight for each"):
        with simulation(ramp_input([1.0, 0.0], [0.0, 1.0, 1.0], 4)):
            pass
