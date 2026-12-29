Gyro-gauge RPMD: gauge fields on the internal modes of the ring polymer
=======================================================================

In RPMD, a vibration that is resonant with an internal mode of the ring polymer gives a
split peak. This example shows it, and removes it with a gauge field, for the stretch of OH
(3716 cm^-1, 32 beads, 109 K). The field couples the two degenerate modes k and P-k of a pair
(P is the number of beads) with a force perpendicular to their velocity:

    dp_k/dt = -m omega_k^2 q_k + 2 Gamma_k p_(P-k)
    dp_(P-k)/dt = -m omega_k^2 q_(P-k) - 2 Gamma_k p_k

It does no work, so it changes neither the conserved quantity nor the canonical averages, and
shifts the frequency of the pair from omega_k to sqrt(omega_k^2 + Gamma_k^2), in axes that
rotate with Gamma_k. It is set in `<normal_modes>`, in one of two ways:

```xml
<gauge units='inversecm'> [ 200 ] </gauge>                         <!-- Gamma_k = k * 200 cm^-1 -->
<gauge style='manual' units='inversecm'> [ 0, 0, 0, 3219, ... ] </gauge>   <!-- Gamma_1, Gamma_2, ... -->
```

The first is the gauge RPMD of J. A. Geuther and J. O. Richardson (arXiv:2612.29098). The
second is an extension of it, with a value for each of the (P-1)/2 pairs (rounded down), so that
a field can act on the resonant modes only. The centroid feels a pair at twice its frequency:
here the fourth pair has omega_4 = 1855 cm^-1, and 2 omega_4 matches the stretch. A field of
3219 cm^-1 doubles the frequency of the pair, which moves the resonance to 7431 cm^-1, far from
the stretch.

Notes:

* The momenta are mass times velocity, as without field, rather than the canonical ones. A
  field can be switched on in a restart, without changing the momenta.
* The time step must resolve the highest frequency of each pair in fixed axes, sqrt(omega_k^2 +
  Gamma_k^2) + |Gamma_k|: the integration becomes unstable when its product with the time step
  approaches pi. Here a uniform field of 1000 cm^-1 is stable with 0.25 fs, but not with 0.5 fs.
  `<normal_modes propagator='cayley'>` does not have this limit, see `../gyro_gauge_rpmd_cayley`.
* Fields need the `rpmd` frequencies and the `exact` or `cayley` propagator, and cannot be used
  with open paths or bosons.

Run
---

Each of the 64 atoms of `init.xyz` is the bond vector of an independent molecule, with a
harmonic bond (`oh_bond.py`, evaluated within i-PI: there are no drivers to start). It has the
mass of H rather than the reduced mass of OH, and the force constant gives the frequency of the
stretch. `input.xml` equilibrates the molecules for 1 ps. The dynamics then continue for 4 ps
without thermostat, which takes less than a minute:

```bash
i-pi input.xml
sed -e "s/mode='nvt'/mode='nve'/" -e "s/<total_steps>4000</<total_steps>20000</" RESTART > nve.xml
i-pi nve.xml
```

The peaks of the spectrum of the length of the bond, taken from the centroids, are given by

```python
import numpy as np
from ipi import read_trajectory

bonds = np.array([frame.positions for frame in read_trajectory("simulation.xc.xyz")])
length = np.linalg.norm(bonds, axis=-1)[-4000:]  # one frame per fs, without thermostat
length = length.reshape(4, 1000, -1)  # averages the spectra of 1 ps segments
length = (length - length.mean(axis=1, keepdims=True)) * np.hanning(1000)[:, None]
power = (abs(np.fft.rfft(length, 32000, axis=1)) ** 2).mean(axis=(0, 2))
wavenumber = np.fft.rfftfreq(32000, 1.0) / 2.99792458e-5  # in cm^-1
power, wavenumber = power[3000:4500], wavenumber[3000:4500]
for i in range(1, len(power) - 1):
    if power[i] > max(power[i - 1], power[i + 1], 0.2 * power.max()):
        print(f"{wavenumber[i]:.0f} cm^-1, height {power[i] / power.max():.2f}")
```

This gives a single peak at 3711 cm^-1, and two peaks, at 3602 and 3809 cm^-1, without the field
(removing `<normal_modes>` from `input.xml`). They move by up to 10 cm^-1 with another seed.
