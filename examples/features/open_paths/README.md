Open path integral calculations for momentum distribution. 
=================================================

`one_path`: An open-path integral calculation with one atom represented with an open path while all others are represented with a closed path. This setup can be used for rigorous estimation of the momentum distribution of a particle. 

`multi_path`: An open-path integral calculation with multiple atoms of a single atom type are represented with an open path while all others are represented with a closed path. Practically, this allows to average the momentum distribution over multiple atoms but it is not a rigorous way to estimate the momentum distribution of an atom if the kinetic energies of the different atoms are correlated.  

`eco_multi_path`: The same setup as `multi_path`, with economised (Eco) springs for both the closed and the open paths (`<frequencies style='eco' units='inversecm'> [4000] </frequencies>`, where the argument is the highest physical frequency of the system), which converge with about a quarter of the beads of a Trotter calculation [Zheng, Manolopoulos and Ceriotti, arXiv:2612.37703]. The open-chain fit uses a fixed Gaussian endpoint variance, printed in the i-PI log. To use the same kernel for atom 2, run the following command from `eco_multi_path_liquid_water`.

`python ../../../../tools/py/get_np_rad.py -qfile simulation.002.q -ffile simulation.002.f -P 16 -T 300 -m 1.008 -wmax 4000 -der -bsize 50`

Among the scripts in `tools/py`, only `get_np_rad.py` supports the Eco kernel. The end-to-end vectors of all the open paths can also be obtained from the trajectories of the first and last bead (`posA` and `posB`).
