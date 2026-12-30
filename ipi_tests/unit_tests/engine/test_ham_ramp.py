"""The Hamiltonian weights of the ensemble are the weights of the force
components, and a ramp (ham_ramp) switches between them."""

import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest

from ipi.utils.array_backend import to_numpy, xp
from ipi_tests.unit_tests.engine.inputs import harmonic_input

# force constants of the harmonic force components: U_i = 0.5 k_i |q|^2
SPRINGS = np.array([0.5, 1.2, 0.3])


def components_input(ncomponents, **options):
    """The tree of a harmonic input with `ncomponents` force components."""

    root = ET.fromstring(harmonic_input(**options))
    for k in range(1, ncomponents):
        ff = ET.SubElement(root, "ffdirect", name=f"harmonic{k}")
        ET.SubElement(ff, "pes").text = "harmonic"
        ET.SubElement(ff, "parameters").text = f"{{k1: {SPRINGS[k]}}}"
        ET.SubElement(root.find("system/forces"), "force", forcefield=f"harmonic{k}")
    return root


def ramp_input(h_start, h_end, total_steps, ramp_first=False, **options):
    """Harmonic input with one force component for each weight, and a ramp of
    the Hamiltonian weights after (or before) the dynamics."""

    root = components_input(len(h_start), **options)
    system = root.find("system")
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
def test_weights_are_those_of_the_force_components(simulation, nbeads):
    """The forces and the potential are the sums of those of the components
    times their Hamiltonian weights, and there is no bias."""

    h = np.array([0.3, 1.7])
    with simulation(ramp_input(h, h, 1, nbeads=nbeads)) as sim:
        s = sim.syslist[0]
        sim.run(steps=3, write_outputs=False)
        q = host(s.beads.q)
        spring = h @ SPRINGS[:2]
        np.testing.assert_allclose(host(s.forces.f), -spring * q, rtol=1e-12)
        np.testing.assert_allclose(
            float(host(s.forces.pot)), 0.5 * spring * (q**2).sum(), rtol=1e-12
        )
        assert not s.ensemble.has_bias
        assert float(host(s.ensemble.bias.pot)) == 0
        # the potentials of the components without weights are the derivatives
        # of the potential with respect to the weights
        for i in range(2):
            np.testing.assert_allclose(
                float(host(s.properties[f"pot_component_raw({i})"][0])),
                0.5 * SPRINGS[i] * (q**2).sum() / nbeads,
                rtol=1e-12,
            )


def test_weights_of_the_ensemble_replace_those_of_the_components(simulation):
    """The Hamiltonian weights are by default the weights given to the force
    components, and replace them if they are given in the ensemble."""

    def weights(hweights):
        root = components_input(2)
        root.find("system/forces")[1].set("weight", "0.5")
        if hweights is not None:
            ensemble = root.find("system/ensemble")
            ET.SubElement(ensemble, "hamiltonian_weights").text = str(hweights)
        with simulation(ET.tostring(root, encoding="unicode")) as sim:
            s = sim.syslist[0]
            return list(s.ensemble.hweights), [
                float(c.weight) for c in s.forces.mforces
            ]

    assert weights(None) == ([1.0, 0.5], [1.0, 0.5])
    assert weights([0.3, 1.7]) == ([0.3, 1.7], [0.3, 1.7])
    with pytest.raises(ValueError, match="hamiltonian_weights must have one weight"):
        weights([0.3])


def test_weights_scale_each_mts_level(simulation):
    """With multiple time stepping, each component is scaled at its own levels:
    the dynamics is that with the same weights given to the force components."""

    h = np.array([0.6, 0.4])

    def trajectory(hweights, weights):
        root = components_input(2, nbeads=4, timestep=0.05)
        forces = root.find("system/forces")
        # the second component is the full force, the first its reference
        for force, mts, weight in zip(forces, ["[-1, 1]", "[1, 0]"], weights):
            ET.SubElement(force, "mts_weights").text = mts
            force.set("weight", str(weight))
        ET.SubElement(root.find("system/motion/dynamics"), "nmts").text = "[1, 4]"
        if hweights is not None:
            ensemble = root.find("system/ensemble")
            ET.SubElement(ensemble, "hamiltonian_weights").text = str(hweights)
        with simulation(ET.tostring(root, encoding="unicode")) as sim:
            s = sim.syslist[0]
            # the force constant of each level
            levels = [-host(s.forces.mts_forces[i].f) / host(s.beads.q) for i in (0, 1)]
            sim.run(steps=10, write_outputs=False)
            return levels + [host(s.beads.q), host(s.beads.p)]

    scaled = trajectory(h.tolist(), [1, 1])
    np.testing.assert_allclose(
        scaled[0], h[1] * SPRINGS[1] - h[0] * SPRINGS[0], rtol=1e-12
    )
    np.testing.assert_allclose(scaled[1], h[0] * SPRINGS[0], rtol=1e-12)
    for a, b in zip(scaled, trajectory(None, h)):
        np.testing.assert_allclose(a, b, rtol=1e-12, atol=1e-14)


def test_clones_of_the_forces_follow_the_weights(simulation):
    """The copies of the forces and of the bias on other beads, as used by
    estimators and optimizers, have the weights of the ensemble as these change."""

    root = ET.fromstring(ramp_input([1.0, 0.0], [0.2, 1.5], 4))
    ensemble = root.find("system/ensemble")
    ET.SubElement(ET.SubElement(ensemble, "bias"), "force", forcefield="harmonic1")
    ET.SubElement(ensemble, "bias_weights").text = "[0.4]"
    with simulation(ET.tostring(root, encoding="unicode")) as sim:
        s = sim.syslist[0]
        beads, cell = s.beads.clone(), s.cell.clone()
        clones = [(f, f.clone(beads, cell)) for f in (s.forces, s.ensemble.bias)]
        for _ in range(3):
            sim.run(steps=1, write_outputs=False)
            beads.q_[:] = s.beads.q
            for forces, clone in clones:
                assert float(host(forces.pot)) != 0
                np.testing.assert_allclose(host(clone.f), host(forces.f), rtol=1e-12)
                assert float(host(clone.pot)) == pytest.approx(
                    float(host(forces.pot)), rel=1e-12
                )


def test_suzuki_chin_terms_follow_the_weights(simulation):
    """The high-order terms, that are not linear in the forces, are those of
    the forces with the weights of the ensemble."""

    h_end = [0.2, 1.5]
    with simulation(ramp_input([1.0, 0.0], h_end, 3, nbeads=4)) as sim:
        s = sim.syslist[0]
        sim.run(steps=3, write_outputs=False)
        q = host(s.beads.q)
        ramped = [host(s.forces.potsc), host(s.forces.fsc)]
    # the same weights, given to the force components
    root = components_input(2, nbeads=4)
    for force, weight in zip(root.find("system/forces"), h_end):
        force.set("weight", str(weight))
    with simulation(ET.tostring(root, encoding="unicode")) as sim:
        s = sim.syslist[0]
        s.beads.q_[:] = xp.asarray(q)
        assert abs(float(host(s.forces.potsc))) > 0
        for a, b in zip(ramped, [host(s.forces.potsc), host(s.forces.fsc)]):
            np.testing.assert_allclose(a, b, rtol=1e-10, atol=1e-14)


def test_component_with_zero_weight_is_not_evaluated(simulation):
    """A component is not computed while its weight is zero, e.g. after a ramp
    has switched it off."""

    with simulation(ramp_input([1.0, 0.0], [0.0, 1.0], 2)) as sim:
        requests = []
        for name, ff in sim.fflist.items():

            def queue(*args, name=name, queue=ff.queue, **kwargs):
                requests.append(name)
                return queue(*args, **kwargs)

            ff.queue = queue
        sim.run(steps=2, write_outputs=False)
        assert set(requests) == {"harmonic", "harmonic1"}
        requests.clear()
        sim.run(steps=3, write_outputs=False)
        assert set(requests) == {"harmonic1"}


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


@pytest.mark.parametrize(
    "total, new, end",
    [(4, 10, 10), (10, 5, 5), (10, 3, 4), (10, 2, 4), (4, 4, 4)],
    ids=["longer", "shorter", "ends at the current step", "already past", "same"],
)
def test_ramp_length_changed_in_a_restart(simulation, monkeypatch, total, new, end):
    """If the length of the ramp is changed in a restart, the weights go on
    linearly from the current ones to the final ones, with no jump, and the
    work is that of all the changes of the weights."""

    warnings = []
    monkeypatch.setattr(
        "ipi.engine.motion.ramp.warning", lambda m, v: warnings.append(m)
    )
    h_start, h_end = np.array([1.0, 0.0]), np.array([0.2, 1.5])
    restart = 3
    with simulation(ramp_input(h_start, h_end, total)) as sim:
        sim.run(steps=restart, write_outputs=False)
        weights, work = host(sim.syslist[0].ensemble.hweights), ramp_work(sim)
        econs = float(host(sim.syslist[0].ensemble.econs))
    np.testing.assert_allclose(weights, h_start + restart / total * (h_end - h_start))

    root = ET.fromstring(Path("RESTART").read_text())
    root.find(".//ham_ramp/total_steps").text = str(new)
    with simulation(ET.tostring(root, encoding="unicode")) as sim:
        s = sim.syslist[0]
        np.testing.assert_allclose(s.ensemble.hweights, weights, rtol=1e-14)
        assert float(host(s.ensemble.econs)) == pytest.approx(econs, rel=1e-12)
        assert len(warnings) == (new != total)
        for step in range(restart + 1, end + 3):
            old = host(s.ensemble.hweights)
            sim.run(steps=1, write_outputs=False)
            x = min((step - restart) / (end - restart), 1.0)
            np.testing.assert_allclose(
                s.ensemble.hweights, weights + x * (h_end - weights), rtol=1e-12
            )
            energies = 0.5 * SPRINGS[:2] * (host(s.beads.q) ** 2).sum()
            work += (host(s.ensemble.hweights) - old) @ energies
        np.testing.assert_array_equal(s.ensemble.hweights, h_end)
        assert ramp_work(sim) == pytest.approx(work, rel=1e-10)
        # the changes of the weights are not in the conserved quantity
        assert abs(float(host(s.ensemble.econs)) - econs) < 1e-3 * abs(work)


@pytest.mark.parametrize("total_steps", [None, 0, -5])
def test_ramp_needs_its_total_steps(simulation, total_steps):
    """Without its number of steps, the ramp would be over at the start."""

    root = ET.fromstring(ramp_input([1.0, 0.0], [0.0, 1.0], total_steps))
    if total_steps is None:
        options = root.find(".//ham_ramp")
        options.remove(options.find("total_steps"))
    with pytest.raises(ValueError, match="ham_ramp needs total_steps"):
        with simulation(ET.tostring(root, encoding="unicode")):
            pass


def test_weights_must_match_force_components(simulation):
    with pytest.raises(ValueError, match="one weight for each"):
        with simulation(ramp_input([1.0, 0.0], [0.0, 1.0, 1.0], 4)):
            pass
