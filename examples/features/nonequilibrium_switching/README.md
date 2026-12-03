Non-equilibrium switching between two potentials
================================================

The `vary_weight` attribute of `<forces>` switches the system linearly from one force
component to another along a run, as in non-equilibrium (Jarzynski or Crooks) estimates of
free energy differences, or to prepare a system in a new potential gradually:

```xml
<forces vary_weight='harmonic-1'>
  <force forcefield='harmonic-1' weight='1.0'/>
  <force forcefield='harmonic-2' weight='0.0'/>
</forces>
```

`vary_weight` names the component that is switched off: by its `name`, or else by its
`forcefield`. There must be exactly two components, with weights 1 and 0. At the end of
every step the weights become 1 - lambda and lambda, with lambda = k / `vary_steps` after k
steps: `vary_steps` is the step at which the switch ends (by default `total_steps`), after
which the weights stay 0 and 1.

Outputs:

* `vary_weight_lambda`: the progress of the switch, the weight of the component switched on;
* `noneq_work`: the non-equilibrium work done on the system by the switch, per bead (in the units of
  `potential`): the sum, over the steps, of the change of the energy at fixed positions and
  momenta when the weights change. For path integrals, exp(-beta W) with beta = 1/kT at the
  physical temperature gives the free energy difference of the ring polymer with the number
  of beads of the simulation.

The work is taken out of the conserved quantity (as for the hills of metadynamics), so that
`conserved` stays constant, up to an O(dt^2) drift: the integrator conserves a shadow
energy that depends on lambda, and each switch leaves a small remainder of it.

The checkpoints store the current weights, `vary_steps` and the accumulated work
(`noneq_work`), so that a restart continues the switch. To start a switch from an equilibrated
configuration, take the `RESTART` file of a run with fixed weights, add `vary_weight` to its
`<forces>`, and set `vary_steps` to the step at which the switch should end: the switch goes
linearly from the current step to that one. Changing `vary_steps` in a restart likewise
continues the switch linearly from the weights of the checkpoint.

With `--jit`, the steps of a system with `vary_weight` are not compiled (the compiled steps
would keep the weights they were compiled with), and run eagerly. `vary_weight` cannot be used
on the `<bias>` of an ensemble.

Examples
~~~~~~~~

`harmonic_pimd`: path-integral dynamics of a hydrogen atom (4 beads, 300 K, PILE_L thermostat)
switched in 400 fs from a harmonic potential with force constant 1.3 a.u. along x to one with
0.8 a.u. Both have a force constant of 10 a.u. along y and z, so only x changes. The two
potentials are evaluated within i-PI (`<ffdirect>`), so there are no drivers to start: run it
with `i-pi input.xml`. It takes a few seconds.

For this system the free energy difference is analytic. With P beads, the normal modes of the
ring polymer along x have frequencies sqrt(k/m + w_j^2), with w_j = 2 P kT / hbar sin(j pi / P),
so that

    Delta F_P = kT/2 sum_j ln[(k_2/m + w_j^2) / (k_1/m + w_j^2)] = -8.776e-4 Ha (-23.9 meV)

for P = 4 (-2.306e-4 Ha in the classical limit, P = 1). The mean work is never below this
value, and approaches it for slow switches. A Jarzynski estimate follows from several
trajectories with different seeds, e.g. run in folders `seed_*` (changing `<seed>` in
`input.xml`):

```python
import glob
import numpy as np
from ipi.utils.units import Constants, unit_to_internal

kT = Constants.kb * unit_to_internal("temperature", "kelvin", 300)
# the last column of simulation.out is noneq_work, in atomic units
work = np.array([np.loadtxt(f)[-1, -1] for f in glob.glob("seed_*/simulation.out")])
print("<W> =", work.mean(), "+-", work.std() / np.sqrt(len(work)))
print("Jarzynski Delta F =", -kT * np.log(np.mean(np.exp(-(work - work.min()) / kT))) + work.min())
```

Eight such trajectories give a mean work within its statistical error (about 5e-5 Ha) of the
analytic value. The starting configuration of this example is not equilibrated in the first
potential: for production estimates, start each switch from configurations sampled with
fixed weights, as described above.
