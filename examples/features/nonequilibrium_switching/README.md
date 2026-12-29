Non-equilibrium switching between two potentials
================================================

The `ham_ramp` motion class changes the `hamiltonian_weights` of the ensemble linearly along
a run, from `h_start` to `h_end` in `total_steps` steps. Combined with a dynamics in a
`multi` motion, it switches the system from one Hamiltonian to another, as in non-equilibrium
(Jarzynski or Crooks) estimates of free energy differences, or to move a system gradually
to a new potential:

```xml
<forces>
  <force forcefield='harmonic-1'/>
  <force forcefield='harmonic-2'/>
</forces>
<motion mode='multi'>
  <motion mode='dynamics'> ... </motion>
  <motion mode='ham_ramp'>
    <ham_ramp>
      <h_start> [ 1, 0 ] </h_start>
      <h_end> [ 0, 1 ] </h_end>
      <total_steps> 4000 </total_steps>
    </ham_ramp>
  </motion>
</motion>
```

There is one weight for each `<force>` component, in the same order, and any number of
components: `[1, 0]` to `[1, 1]` switches on the second component on top of the first.
The Hamiltonian weights are the weights of the force components, and replace their `weight`
attribute. After `k` steps the weights are `h_start + k/total_steps (h_end - h_start)`, and
they stay at `h_end` after `total_steps`, which must be given: it is not that of the
simulation. The ramp sets the weights from the start of the run, replacing the
`hamiltonian_weights` given in `<ensemble>`. With the ramp after the dynamics, as above, each
step runs with the weights set at the end of the previous one.

`potential`, `forces` and the other properties are those of the potential with the current
weights, which is the one that is sampled. With multiple time stepping each component is
scaled at its own levels, so a force and its reference should be given the same weight. A
component is not computed while its weight is zero, unless an output asks for it.

Outputs:

* `hweights_component(i)`: the current weight of component `i`;
* `ham_ramp_work`: the non-equilibrium work done on the system by the ramp, per bead (as
  `potential`): the sum, over the steps, of the change of the energy at fixed positions and
  momenta when the weights change. For path integrals, exp(-beta W) with beta = 1/kT at the
  physical temperature gives the free energy difference of the ring polymer with the number
  of beads of the simulation;
* `pot_component_raw(i)`: the potential of component `i` without its weight. Here it is the
  derivative of `potential` with respect to weight `i` (the integrand of thermodynamic
  integration), and the potential with any other weights is a linear combination of these.

The work is taken out of the conserved quantity (as for the hills of metadynamics), so that
`conserved` stays constant within the integration error.

The checkpoints store the current weights, the step of the ramp (`current_step`) and the
work, so that a restart continues the ramp. To start a switch from an equilibrated
configuration, take the `RESTART` file of a run with fixed weights, and put its `<motion>`
in a `multi` motion together with the `ham_ramp`. To make a switch that has already started
longer or shorter, change the `total_steps` of the ramp in the `RESTART` file (and those of the
simulation): it continues linearly from the current weights, and reaches `h_end` at the new
step. A warning says so.

With `--jit`, the steps of a system with a `multi` motion are not compiled, and run eagerly.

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
# the last column of simulation.out is ham_ramp_work, in atomic units
work = np.array([np.loadtxt(f)[-1, -1] for f in glob.glob("seed_*/simulation.out")])
print("<W> =", work.mean(), "+-", work.std() / np.sqrt(len(work)))
print("Jarzynski Delta F =", -kT * np.log(np.mean(np.exp(-(work - work.min()) / kT))) + work.min())
```

Sixteen such trajectories give a mean work of -8.63e-4 Ha with a statistical error of 3e-5 Ha,
and a Jarzynski estimate of -8.71e-4 Ha. The starting configuration of this example is not
equilibrated in the first potential: for production estimates, start each switch from
configurations sampled with fixed weights, as described above.
