Gyro-gauge RPMD with the Cayley propagator
==========================================

A gauge field makes the internal modes of the ring polymer rotate with frequencies of up to
s_k + |Gamma_k|, with s_k = sqrt(omega_k^2 + Gamma_k^2), which is very fast for strong fields.
i-PI applies the forces of the potential once per time step, as a kick, and lets the ring
polymer move freely in between. If a mode makes about half a turn between two kicks, all the
kicks push it in step with its motion, like a swing, and its energy grows without limit. With
the `exact` propagator, the time step dt must thus be well below pi / (s_k + |Gamma_k|). The
`cayley` propagator advances a rotation of frequency f by 2 arctan(f dt / 2) instead of f dt,
which is always less than half a turn, so that this cannot occur:

```xml
<normal_modes propagator='cayley'>
  <gauge units='inversecm'> [ 1000 ] </gauge>   <!-- Gamma_k = k * 1000 cm^-1 -->
</normal_modes>
```

This example has the same molecules as `../gyro_gauge_rpmd`, which explains the method, but this
field and twice the time step, 0.5 fs. The limit of the fastest pair is 0.54 fs.

Run
---

`input.xml` equilibrates the molecules for 1 ps. The dynamics then continue for 4 ps without
thermostat:

```bash
i-pi input.xml
sed -e "s/mode='nvt'/mode='nve'/" -e "s/<total_steps>2000</<total_steps>10000</" RESTART > nve.xml
i-pi nve.xml
```

Without thermostat, the conserved quantity (third column of `simulation.out`, in hartree for the
64 molecules) stays within 1.5 meV per molecule. With `propagator='exact'`, it grows by more than
5 eV per molecule. This energy goes to the fast internal modes and hardly changes the spectrum,
so check the conserved quantity and not only the peaks.

The script in `../gyro_gauge_rpmd/README.md` gives a single peak at 3680 cm^-1, and two peaks, at
3611 and 3815 cm^-1, without the field.
