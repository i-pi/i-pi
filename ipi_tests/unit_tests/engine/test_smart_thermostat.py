"""Tests of the smart thermostat, a GLE with a drift matrix from a library."""

# This file is part of i-PI.
# See the "licenses" directory for full license information.

import numpy as np
import pytest

from ipi.engine.thermostats import ThermoGLE
from ipi.inputs.thermostats import InputThermo
from ipi.utils.array_backend import to_numpy
from ipi.utils.io.inputs.io_xml import xml_parse_string
from ipi.utils.smartgle import SMART_GLE_MAX_N, smart_gle_A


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
    """mode='smart' creates a GLE thermostat with the matrix of the library."""
    thermostat = fetch_thermostat(
        "<thermostat mode='smart'> <target_timescale units='femtosecond'> 100 "
        "</target_timescale> <n_gle> 3 </n_gle> </thermostat>"
    )
    assert type(thermostat) is ThermoGLE
    femtosecond = 41.341374575751
    np.testing.assert_allclose(
        to_numpy(thermostat.A), smart_gle_A(100 * femtosecond, 3), rtol=1e-7
    )


@pytest.mark.parametrize(
    "fields",
    [
        "<n_gle> 3 </n_gle>",
        "<target_timescale> 10 </target_timescale> <n_gle> 10 </n_gle>",
        "<target_timescale> 10 </target_timescale> <n_gle> -1 </n_gle>",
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
