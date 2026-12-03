"""Linear switch between two force components along a run (`vary_weight`).

The weight of the component named by `vary_weight` goes from 1 to 0, that of
the other from 0 to 1, at the end of every step until `vary_steps`. The change
of the energy at each switch is the work done on the system, accumulated in
`System.noneq_work` and taken out of the conserved quantity.
"""

import copy
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest

from ipi.utils.array_backend import to_numpy
from ipi_tests.unit_tests.engine.inputs import harmonic_input

# U = 0.25 |q|^2 for the component switched off, U = |q|^2 for the other
SOFT, STIFF = 0.5, 2.0


def switch_input(
    nbeads=2,
    total_steps=8,
    vary="soft",
    weights=(1.0, 0.0),
    forcefields=("soft", "stiff"),
    names=("", ""),
    attributes=None,
    thermostat=None,
    timestep=0.02,
    interleave=False,
):
    """The two atoms of `harmonic_input`, with the forces switched from the
    'soft' harmonic forcefield to the 'stiff' one (or as given)."""

    root = ET.fromstring(
        harmonic_input(
            nbeads=nbeads,
            thermostat=thermostat,
            interleave=interleave,
            timestep=timestep,
        )
    )
    root.find("total_steps").text = str(total_steps)
    soft = root.find("ffdirect")
    soft.set("name", "soft")
    soft.find("parameters").text = f"{{k1: {SOFT}}}"
    stiff = copy.deepcopy(soft)
    stiff.set("name", "stiff")
    stiff.find("parameters").text = f"{{k1: {STIFF}}}"
    root.insert(list(root).index(soft) + 1, stiff)

    forces = root.find("system/forces")
    forces.clear()
    if vary is not None:
        forces.set("vary_weight", vary)
    for key, value in (attributes or {}).items():
        forces.set(key, str(value))
    for ff, weight, name in zip(forcefields, weights, names):
        force = ET.SubElement(forces, "force", forcefield=ff, weight=str(weight))
        if name:
            force.set("name", name)
    return root


def xml(root):
    return ET.tostring(root, encoding="unicode")


def weights(forces):
    return [float(fc.weight) for fc in forces.mforces]


def raw_pots(system):
    """The potentials of the two components, unweighted and summed over the
    beads of the system."""

    return [
        float(to_numpy(system.forces.pots_component(k, weighted=False).sum()))
        for k in range(2)
    ]


def test_lambda_is_linear_in_the_step_and_ends_at_one(simulation):
    """After k steps, the weights are 1 - k/vary_steps and k/vary_steps (exactly
    0 and 1 at the end of the switch, and afterwards), for the bound
    components and the input ones, whatever the length of each run."""

    with simulation(xml(switch_input(total_steps=8))) as sim:
        s = sim.syslist[0]
        assert s.vary_steps == 8
        assert weights(s.forces) == [1.0, 0.0]
        assert s.properties["vary_weight_lambda"][0] == 0.0
        for k, steps in zip((1, 3, 4, 8, 11), (1, 2, 1, 4, 3)):
            sim.run(steps=steps)
            lam = min(k, 8) / 8
            assert s.forces.vary_lambda == pytest.approx(lam, abs=1e-15)
            assert s.properties["vary_weight_lambda"][0] == s.forces.vary_lambda
            assert weights(s.forces) == pytest.approx([1 - lam, lam], abs=1e-15)
            assert [fc.weight for fc in s.fcomp] == weights(s.forces)
        # the end of the switch is exact
        assert weights(s.forces) == [0.0, 1.0]
        # and the scripting interface did not change it
        assert s.vary_steps == 8


def test_vary_steps_ends_the_switch_before_the_run(simulation):
    root = switch_input(total_steps=10, attributes={"vary_steps": 4})
    with simulation(xml(root)) as sim:
        s = sim.syslist[0]
        sim.run(steps=2)
        assert s.forces.vary_lambda == 0.5
        sim.run(steps=2)
        assert weights(s.forces) == [0.0, 1.0]
        work = s.noneq_work
        sim.run(steps=3)
        # no work once the switch is over
        assert weights(s.forces) == [0.0, 1.0]
        assert s.noneq_work == work


@pytest.mark.parametrize("thermostat", [None, "langevin"])
def test_work_is_the_change_of_energy_and_the_conserved_quantity_is_kept(
    thermostat, simulation
):
    """The work of each switch is the change of lambda times the difference of
    the potentials of the components at the current positions, and it is taken
    out of the conserved quantity. The potential is the weighted sum of the
    components."""

    nbeads, nsteps = 2, 40
    root = switch_input(nbeads=nbeads, total_steps=nsteps, thermostat=thermostat)
    with simulation(xml(root)) as sim:
        s = sim.syslist[0]
        econs, work = [float(s.ensemble.econs)], 0.0
        lam = 0.0
        for k in range(nsteps):
            sim.run(steps=1)
            off, on = raw_pots(s)
            new_lam = s.forces.vary_lambda
            work += (new_lam - lam) * (on - off) / nbeads
            lam = new_lam
            assert s.noneq_work == pytest.approx(work, rel=1e-12, abs=1e-15)
            assert s.properties["noneq_work"][0] == s.noneq_work
            assert float(s.forces.pot) == pytest.approx(
                (1 - lam) * off + lam * on, rel=1e-12
            )
            econs.append(float(s.ensemble.econs))

    # the switch does a sizeable work, compared with the drift of the dynamics
    assert abs(work) > 1e-2
    assert np.ptp(econs) / nbeads < 1e-3 * abs(work)


def test_drift_of_the_conserved_quantity_vanishes_as_dt_squared(simulation):
    """The integrator conserves a shadow energy, H + O(dt^2), that depends on
    lambda: each switch leaves an O(dt^2) remainder in the conserved quantity,
    and the drift over a switch of fixed duration goes as dt^2, while the
    work converges. An error in the work (e.g. at other positions than those
    of the switch) would not vanish."""

    def drift_and_work(nsteps, dt):
        root = switch_input(total_steps=nsteps, timestep=dt)
        with simulation(xml(root)) as sim:
            s = sim.syslist[0]
            econs = float(s.ensemble.econs)
            sim.run(steps=nsteps, write_outputs=False)
            return float(s.ensemble.econs) - econs, s.noneq_work

    coarse, coarse_work = drift_and_work(40, 0.02)
    fine, fine_work = drift_and_work(80, 0.01)
    assert 3.5 < coarse / fine < 4.5
    assert abs(fine) < 1e-4 * abs(fine_work)
    assert fine_work == pytest.approx(coarse_work, rel=1e-2)


def test_restart_continues_the_switch(restart_states):
    """A run interrupted and restarted from its checkpoint gives the weights, the
    work and the trajectory of an uninterrupted one."""

    def snapshot(sim):
        s = sim.syslist[0]
        return np.concatenate(
            [
                weights(s.forces),
                [s.noneq_work, float(s.ensemble.eens), s.vary_steps],
                to_numpy(s.beads.q).ravel(),
                to_numpy(s.beads.p).ravel(),
            ]
        )

    root = switch_input(total_steps=6, thermostat="langevin")
    continuous, restarted = restart_states(xml(root), snapshot, steps=(2, 4))
    assert continuous[:2].tolist() == [0.0, 1.0]
    np.testing.assert_allclose(restarted, continuous, rtol=1e-10, atol=1e-14)


def test_checkpoint_stores_the_state_of_the_switch(simulation):
    with simulation(xml(switch_input(total_steps=8))) as sim:
        sim.run(steps=2)
        s = sim.syslist[0]
        work = s.noneq_work
    restart = ET.fromstring(Path("RESTART").read_text())
    forces = restart.find("system/forces")
    assert forces.get("vary_weight") == "soft"
    assert int(forces.get("vary_steps")) == 8
    assert float(forces.get("noneq_work")) == pytest.approx(work, rel=1e-14)
    stored = [float(f.get("weight")) for f in forces.findall("force")]
    assert stored == pytest.approx([0.75, 0.25], rel=1e-14)


def test_restart_with_a_later_end_continues_linearly(simulation):
    """Changing vary_steps in a restart moves lambda linearly from its value in
    the checkpoint to 1 at the new end."""

    with simulation(xml(switch_input(total_steps=8))) as sim:
        sim.run(steps=2)
    restart = ET.fromstring(Path("RESTART").read_text())
    restart.find("system/forces").set("vary_steps", "14")
    with simulation(xml(restart)) as sim:
        s = sim.syslist[0]
        assert s.forces.vary_lambda == pytest.approx(0.25, abs=1e-15)
        for k in (5, 8, 14):
            sim.run(steps=k - sim.step)
            expected = 0.25 + 0.75 * (k - 2) / 12
            assert s.forces.vary_lambda == pytest.approx(expected, abs=1e-14)
        assert weights(s.forces) == [0.0, 1.0]


def test_restart_after_the_end_completes_the_switch(simulation, monkeypatch):
    """A switch that should already be over is completed at the next step, with
    a warning."""

    import ipi.engine.system

    with simulation(xml(switch_input(total_steps=8))) as sim:
        sim.run(steps=3)
    restart = ET.fromstring(Path("RESTART").read_text())
    restart.find("system/forces").set("vary_steps", "2")
    messages = []
    monkeypatch.setattr(
        ipi.engine.system, "warning", lambda msg, *args: messages.append(msg)
    )
    with simulation(xml(restart)) as sim:
        s = sim.syslist[0]
        assert any("is not after the current step 3" in m for m in messages)
        assert s.forces.vary_lambda == pytest.approx(3 / 8, abs=1e-15)
        sim.run(steps=1)
        assert weights(s.forces) == [0.0, 1.0]


def test_copies_of_the_forces_follow_the_weights(simulation):
    """The clones of the forces (e.g. those of the estimators and of the
    fourth-order Suzuki-Chin terms) and the bias of the Hamiltonian weights
    see the current weights, also when created after the switch started."""

    with simulation(xml(switch_input(total_steps=8))) as sim:
        s = sim.syslist[0]
        early = s.forces.aux_system(1)[1]
        sim.run(steps=3)
        expected = [5 / 8, 3 / 8]
        assert weights(s.forces) == pytest.approx(expected, abs=1e-15)
        late = s.forces.clone(s.beads.clone(), s.cell.clone())
        copies = [s.properties.dforces, early, late]
        for forces in copies:
            assert weights(forces) == weights(s.forces)
        bias = s.ensemble.bias.mforces
        assert [float(fc.weight) for fc in bias] == weights(s.forces)
        # the clones compute the potential with the current weights
        late.beads.q = s.beads.q
        assert float(late.pot) == pytest.approx(float(s.forces.pot), rel=1e-12)


def test_components_named_on_the_same_forcefield(simulation):
    """The component is found by its name, here with the same forcefield for
    both: the forces do not change, and the switch does no work."""

    root = switch_input(vary="b", forcefields=("soft", "soft"), names=("a", "b"))
    root.find("system/forces").findall("force")[0].set("weight", "0")
    root.find("system/forces").findall("force")[1].set("weight", "1")
    with simulation(xml(root)) as sim:
        s = sim.syslist[0]
        assert (s.forces._vary_off, s.forces._vary_on) == (1, 0)
        sim.run(steps=5)
        assert weights(s.forces) == pytest.approx([5 / 8, 3 / 8], abs=1e-15)
        assert s.noneq_work == pytest.approx(0.0, abs=1e-14)
        q = to_numpy(s.beads.q)

    plain = switch_input(vary=None, forcefields=("soft",), weights=(1.0,))
    with simulation(xml(plain)) as sim:
        sim.run(steps=5)
        np.testing.assert_allclose(q, to_numpy(sim.syslist[0].beads.q), rtol=1e-12)


def test_hamiltonian_weights_are_included_in_the_work(simulation):
    """With Hamiltonian weights, the energy is that of the scaled components
    (through the bias), and so is the work."""

    nbeads = 2
    root = switch_input(nbeads=nbeads, total_steps=10)
    ensemble = root.find("system/ensemble")
    ET.SubElement(ensemble, "hamiltonian_weights", shape="(2)").text = "[0.5, 1.0]"
    with simulation(xml(root)) as sim:
        s = sim.syslist[0]
        econs, work, lam = [float(s.ensemble.econs)], 0.0, 0.0
        for k in range(10):
            sim.run(steps=1)
            off, on = raw_pots(s)
            new_lam = s.forces.vary_lambda
            work += (new_lam - lam) * (on - 0.5 * off) / nbeads
            lam = new_lam
            econs.append(float(s.ensemble.econs))
        assert s.noneq_work == pytest.approx(work, rel=1e-12)
    assert np.ptp(econs) / nbeads < 1e-3 * abs(work)


def test_interleaved_systems_switch_together(simulation):
    """Several systems switch at each step, in tasks with `interleave`, as a
    system alone."""

    root = switch_input(interleave=True)
    with simulation(xml(root)) as sim:
        sim.run(steps=4)
        alone = sim.syslist[0].noneq_work

    root = switch_input(interleave=True)
    first = root.find("system")
    first.set("prefix", "a")
    second = copy.deepcopy(first)
    second.set("prefix", "b")
    root.append(second)
    with simulation(xml(root)) as sim:
        sim.run(steps=4)
        for s in sim.syslist:
            assert s.forces.vary_lambda == 0.5
            assert s.noneq_work == pytest.approx(alone, rel=1e-12)


def test_properties_without_vary_weight(simulation):
    with simulation(harmonic_input()) as sim:
        s = sim.syslist[0]
        assert not s.vary_weight
        assert s.properties["noneq_work"][0] == 0.0
        with pytest.raises(ValueError, match="do not vary"):
            s.properties["vary_weight_lambda"]


def _three_components(root):
    forces = root.find("system/forces")
    ET.SubElement(forces, "force", forcefield="stiff", weight="0")


def _bias(root):
    ensemble = root.find("system/ensemble")
    bias = ET.SubElement(ensemble, "bias", vary_weight="stiff")
    ET.SubElement(bias, "force", forcefield="stiff")


@pytest.mark.parametrize(
    "change, match",
    [
        (_three_components, "exactly two force components"),
        (lambda r: r.find("system/forces").set("vary_weight", "hard"), "exactly one"),
        (
            lambda r: [
                f.set("forcefield", "soft")
                for f in r.find("system/forces").findall("force")
            ],
            "exactly one",
        ),
        (
            lambda r: r.find("system/forces").findall("force")[1].set("weight", "1"),
            "sum to 1",
        ),
        (
            lambda r: [
                f.set("weight", w)
                for f, w in zip(r.find("system/forces").findall("force"), ["2", "-1"])
            ],
            "between 0 and 1",
        ),
        (
            lambda r: r.find("system/forces").set("vary_steps", "-1"),
            "vary_steps must be positive",
        ),
        (_bias, "cannot switch the components of a bias"),
    ],
    ids=[
        "three_components",
        "unknown_component",
        "ambiguous_component",
        "weights_do_not_sum_to_one",
        "negative_weight",
        "negative_vary_steps",
        "bias",
    ],
)
def test_invalid_inputs(change, match, simulation):
    root = switch_input()
    change(root)
    with pytest.raises(ValueError, match=match):
        with simulation(xml(root)):
            pass


def test_steps_are_not_compiled(simulation, monkeypatch):
    """The compiled steps would keep the weights they were compiled with: with
    vary_weight, the steps of the system run eagerly."""

    import ipi.engine.jit as jit

    with simulation(xml(switch_input())) as sim:
        reason = jit.unsupported(sim, sim.syslist[0])
        assert "vary_weight" in reason
        messages = []
        monkeypatch.setattr(jit, "warning", lambda msg, *args: messages.append(msg))
        jit.compile_steps(sim)
        assert any("vary_weight" in m for m in messages)


def test_jax_jit_runs_eagerly_and_matches_numpy(simulation):
    """With JAX and --jit, the switch gives the same results as with numpy."""

    pytest.importorskip("jax")

    def run(**options):
        with simulation(xml(switch_input(total_steps=6)), **options) as sim:
            sim.run(steps=6)
            s = sim.syslist[0]
            return np.concatenate(
                [weights(s.forces), [s.noneq_work], to_numpy(s.beads.q).ravel()]
            )

    reference = run(backend="numpy")
    compiled = run(backend="jax", jit=True)
    np.testing.assert_allclose(compiled, reference, rtol=1e-10, atol=1e-14)
