"""Cache invalidation after an adaptive bias update."""

from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pytest

from ipi.engine.beads import Beads
from ipi.engine.cell import Cell
from ipi.engine.forces import ForceComponent
from ipi.engine.smotion.metad import MetaDyn
from ipi.utils.array_backend import to_numpy, xp
from ipi_tests import test_tools


@pytest.mark.parametrize("work", [0.0, -0.25])
@pytest.mark.parametrize("weight", [0.0, 1.0])
def test_update_refreshes_only_active_bias(work, weight, select_backend):
    """An update can change the force at fixed coordinates even with zero work."""
    select_backend(test_tools.ipi_backend, test_tools.ipi_device)
    beads = Beads(1, 4)
    cell = Cell(xp.eye(3))
    bias = Mock(virial_checked=True)
    other = Mock(virial_checked=True)
    bias.mtd_update.return_value = work

    def evaluate(atoms, cell, reqid):
        updated = bias.mtd_update.call_count
        return {
            "status": "Done",
            "result": [
                1.0 - updated * work,
                np.full(3, 2.0 * updated),
                np.eye(3) * (3.0 * updated),
                {"step": updated},
            ],
        }

    bias.queue.side_effect = evaluate
    other.queue.return_value = {
        "status": "Done",
        "result": [0.0, np.zeros(3), np.zeros((3, 3)), {}],
    }
    fields = {"bias": bias, "other": other}
    active = ForceComponent("bias", nbeads=1)
    unrelated = ForceComponent("other", nbeads=1)
    centroid = Beads(1, 1)
    for component in (active, unrelated):
        component.bind(centroid, cell, fields, output_maker=None)
    ensemble = SimpleNamespace(
        bcomp=[active, unrelated],
        bweights=[weight, 1.0],
        eens=0.0,
        bias=SimpleNamespace(ff=fields, mforces=[active, unrelated]),
    )
    motion = MetaDyn(metaff=["bias"])
    motion.syslist = [SimpleNamespace(beads=beads, cell=cell, ensemble=ensemble)]

    def check_outputs(updated):
        np.testing.assert_array_equal(to_numpy(active.f), np.full((1, 3), 2 * updated))
        np.testing.assert_array_equal(to_numpy(active.vir), np.eye(3) * (3 * updated))
        assert float(active.pot) == 1.0 - updated * work
        assert active.extras["step"] == [updated]

    check_outputs(0)
    np.testing.assert_array_equal(to_numpy(unrelated.f), np.zeros((1, 3)))
    motion.step()
    assert bias.queue.call_count == 1  # Updating the bias does not evaluate it.
    updates = int(weight != 0)
    assert bias.mtd_update.call_count == updates
    assert ensemble.eens == beads.nbeads * work * updates
    check_outputs(updates)
    assert bias.queue.call_count == 1 + updates
    np.testing.assert_array_equal(to_numpy(unrelated.f), np.zeros((1, 3)))
    assert other.queue.call_count == 1
