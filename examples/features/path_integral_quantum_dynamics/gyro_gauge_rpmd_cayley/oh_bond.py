"""Harmonic bond of an OH molecule, in its relative coordinate"""

import numpy as np

from ipi.pes.dummy import Dummy_driver

__DRIVER_NAME__ = "oh_bond"
__DRIVER_CLASS__ = "OHBond_driver"


class OHBond_driver(Dummy_driver):
    """Each particle is a bond vector r, with energy k (|r| - r0)^2 / 2.

    Init parameters:
        :param k: float, force constant (in a.u.)
        :param r0: float, equilibrium bond length (in a.u.)
    """

    def __init__(self, k, r0, *args, **kwargs):
        self.k, self.r0 = k, r0
        super().__init__(*args, **kwargs)

    def compute_structure(self, cell, pos):
        length = np.sqrt((pos**2).sum(axis=1, keepdims=True))
        stretch = length - self.r0
        energy = 0.5 * self.k * (stretch**2).sum()
        return energy, -self.k * stretch * pos / length, np.zeros((3, 3)), ""
