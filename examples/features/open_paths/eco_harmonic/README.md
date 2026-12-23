# Open-path Eco in a harmonic potential

Run `i-pi input.xml` in this directory. The built-in harmonic force field
needs no external driver. The example uses a 16-bead open path for atom 0
at 300 K with a physical frequency cutoff of 4000 cm⁻¹. It is a short test
of the simulation setup.

In `<normal_modes>`, combine `<frequencies style="eco">` with
`<open_paths> [ 0 ] </open_paths>`. The open-chain frequencies are fitted
once at fixed temperature and cutoff. Any atoms outside this list keep the
closed-ring Eco frequencies.

Each row in `eco.q` and `eco.f` contains the positions and forces, respectively,
of the 16 beads in atomic units. The first and last triplets of each position
row give the endpoints. For a direct reconstruction, convolve the distribution
of their displacement with an isotropic Gaussian. Its variance per Cartesian
component is $\beta\hbar^2 u/m$, where
$u=2\tanh(x_{\max}/(2P))/x_{\max}$ and $x_{\max}=\beta\hbar\omega_{\max}$.
Obtain $u$ with `ipi.utils.eco.eco_o_kernel(P, xmax)`. The existing
`tools/py/get_np*.py` scripts assume the Trotter kernel and require adaptation
for Eco data.
