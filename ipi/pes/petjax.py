"""Interface with pet-jax (https://github.com/lab-cosmo/pet-jax), a JAX
implementation of the PET models, such as PET-MAD"""

import numpy as np

from ipi.pes.dummy import Dummy_driver
from ipi.utils.array_backend import backend
from ipi.utils.messages import info, verbosity
from ipi.utils.units import unit_to_internal, unit_to_user

__DRIVER_NAME__ = "petjax"
__DRIVER_CLASS__ = "PETJAX_driver"

jax = None
jnp = None


class PETJAX_driver(Dummy_driver):
    """Driver for PET models (e.g. PET-MAD) evaluated with pet-jax, from a
    checkpoint converted with `petjax-convert`.

    With `neighbors="vesin"` (the default), the structures are evaluated by the
    ASE calculator of pet-jax, which builds the neighbor lists with vesin on
    the host, keeps them while the atoms move less than `skin`, and runs the
    model with JAX. This works with any array backend of i-PI and any system
    size, but the steps are not compiled with `--jit`.

    With `neighbors="jax"`, the neighbor lists are computed by vesin-jax
    inside JAX (with the same Verlet skin, one list for each structure of a
    batch), and the model takes and returns the arrays of the backend (numpy
    or jax). The evaluation is a function of the positions and the cell only,
    so with `--backend jax --jit` it is compiled together with the rest of the
    step, and the structures of a batch (e.g. the beads) are evaluated by the
    model in one call. The number of pairs and of selected neighbors per atom
    are fixed at the start, from the template, with the margins `pair_margin`
    and `extra_neighbors`: the simulation stops with an error if they are
    exceeded.

    Dependencies: pet-jax (`pip install pet-jax`), which installs jax, flax,
    ase and vesin, and for `neighbors="jax"` pet-jax 0.1.1 or later with
    vesin-jax 0.7 or later (`pip install "pet-jax[vesin-jax]"`), which needs
    jax 0.10 or 0.11. The driver enables the 64-bit mode of JAX, for the
    float64 arrays of i-PI; the model still runs in `dtype`.
    The versions that are known to work are in `requirements/petjax.txt`.

    Command-line:
        i-pi-py_driver -m petjax -o template=init.xyz,checkpoint=pet-mad-xs [...]

    Parameters:
        :param template: string, filename of an ASE-readable structure file,
            which gives the atomic numbers, the periodicity and, for
            `neighbors="jax"`, the sizes of the neighbor lists
        :param checkpoint: string, a pet-jax checkpoint directory
        :param dtype: string, "float32" (default) or "float64"
        :param non_conservative: bool, whether to use the forces and stress
            predicted directly by the model (faster, but not conservative)
        :param neighbors: string, "vesin" (default) or "jax"
        :param skin: float, Verlet skin of the neighbor lists, in angstrom
        :param pair_margin: float, ratio between the number of pairs that the
            neighbor lists computed in JAX can hold for each atom and the
            largest number of pairs of an atom of the template
        :param extra_neighbors: int, neighbors per atom selected by the model
            beyond those of the template, for `neighbors="jax"`
        :param matmul_precision: string, the precision of the matrix
            products of JAX: "highest" (default), or "high", which is
            faster on recent NVIDIA GPUs (TensorFloat-32 products) but makes
            the forces too noisy to conserve energy
    """

    def __init__(
        self,
        template,
        checkpoint,
        dtype="float32",
        non_conservative=False,
        neighbors="vesin",
        skin=0.5,
        pair_margin=1.25,
        extra_neighbors=8,
        matmul_precision="highest",
        *args,
        **kwargs,
    ):
        if neighbors not in ("vesin", "jax"):
            raise ValueError(f"neighbors must be 'vesin' or 'jax', not '{neighbors}'")
        self.template = template
        self.checkpoint = checkpoint
        self.dtype = dtype
        self.non_conservative = non_conservative
        self.matmul_precision = matmul_precision
        self.neighbors = neighbors
        self.skin = skin
        self.pair_margin = pair_margin
        self.extra_neighbors = extra_neighbors
        super().__init__(*args, **kwargs)

    def check_parameters(self):
        """Loads the template and the model."""

        global jax, jnp

        try:
            import jax
            import jax.numpy as jnp
            import petjax
            from ase.io import read
        except ImportError as err:
            raise ImportError(
                "could not import pet-jax, which the petjax driver needs: install it "
                "with `pip install pet-jax` (see https://github.com/lab-cosmo/pet-jax, "
                "and requirements/petjax.txt for the versions that are known to work)"
            ) from err

        self.template_ase = read(self.template)
        # the stress is only computed for periodic structures
        self.pbc = np.asarray(self.template_ase.pbc, dtype=bool)
        params, metadata = petjax.load_checkpoint(self.checkpoint)
        model = petjax.UPET(
            **metadata["config"],
            direct_forces=self.non_conservative,
            direct_stress=self.non_conservative and self.pbc.any(),
        )
        if self.neighbors == "vesin":
            # one calculator, with its own neighbor list, for each structure
            # of a batch (e.g. each bead), created when first needed
            self._calculators = []
            self._new_calculator = lambda: petjax.UPETCalculator(
                model,
                params,
                metadata,
                default_dtype=self.dtype,
                matmul_precision=self.matmul_precision,
                stress=bool(self.pbc.any()),
                skin=self.skin,
            )
        else:
            self._setup_jax(petjax, model, params, metadata)

    def _setup_jax(self, petjax, model, params, metadata):
        """Sets up the evaluation with neighbor lists computed by vesin-jax,
        with sizes taken from the template."""

        from petjax.utils import cast_floats

        if backend() == "torch":
            raise ValueError(
                "neighbors='jax' needs the numpy or the jax backend of i-PI: use "
                "neighbors='vesin' with the torch backend"
            )
        try:
            import vesin_jax  # noqa: F401
            from petjax.structure import get_neighbor_list_fn
        except ImportError as err:
            raise ImportError(
                "neighbors='jax' needs pet-jax 0.1.1 or later, with vesin-jax: "
                'install them with `pip install "pet-jax[vesin-jax]"` '
                "(see requirements/petjax.txt)"
            ) from err
        self.backend_arrays = True
        self.traceable = True

        # the arrays of i-PI are float64, also for a float32 model
        jax.config.update("jax_enable_x64", True)
        jax.config.update("jax_default_matmul_precision", self.matmul_precision)
        self._dtype = jnp.float64 if self.dtype == "float64" else jnp.float32

        self._params = cast_floats(params, self._dtype)
        self._predict = petjax.get_predict_fn(model, stress=bool(self.pbc.any()))
        self._cutoff = float(model.cutoff)

        atoms = self.template_ase
        natoms = len(atoms)
        numbers = atoms.get_atomic_numbers()
        try:
            shift = sum(float(metadata["shifts"][int(z)]) for z in numbers)
        except KeyError as err:
            raise ValueError(
                f"The model was not trained on the atomic number {err.args[0]}"
            ) from err
        self._shift = unit_to_internal("energy", "electronvolt", shift)

        # the neighbor lists of the template give the sizes of those
        # computed in the steps: vesin-jax holds the same number of pairs for
        # each atom
        structure = petjax.to_structure(
            atoms, self._cutoff, skin=0.0, bucket_strategy=None
        )
        centers = np.asarray(structure["centers"])[np.asarray(structure["pair_mask"])]
        npairs = int(np.bincount(centers, minlength=1).max())
        selection = petjax.select_edges(
            structure,
            model.num_neighbors_adaptive,
            self._cutoff,
            model.cutoff_width_adaptive,
            method=model.adaptive_cutoff_method,
        )
        k_sel = max(int(selection.counts.max()), 1) + self.extra_neighbors
        # an even number of tokens (the neighbors and the central atom) keeps
        # the attention on XLA's fused path
        self._k_sel = k_sel + k_sel % 2
        self._max_neighbors = max(int(np.ceil(npairs * self.pair_margin)), 1)
        self._natoms = natoms
        self._numbers = np.concatenate([numbers, [0]])

        # one neighbor list, with its own Verlet cache, for each structure of
        # a batch (e.g. each bead), created when first needed
        self._neighbor_lists = []
        self._new_neighbor_list = lambda: get_neighbor_list_fn(
            self._cutoff, self._max_neighbors, skin=self.skin
        )
        self._evaluate = jax.jit(self._evaluate_batch)
        info(
            f" @petjax: neighbor lists computed by vesin-jax: up to "
            f"{self._max_neighbors} pairs per atom ({npairs} in the template) and "
            f"{self._k_sel} selected neighbors per atom",
            verbosity.low,
        )

    def compute(self, cell, pos):
        """Evaluates one structure, or lists of them as one batch."""

        if self.neighbors == "vesin":
            if isinstance(cell, list):
                return [self._compute_with(k, *s) for k, s in enumerate(zip(cell, pos))]
            return self._compute_with(0, cell, pos)
        batched = isinstance(cell, list)
        cells = jnp.stack(cell) if batched else jnp.asarray(cell)[None]
        positions = jnp.stack(pos) if batched else jnp.asarray(pos)[None]
        energies, forces, virials = self._evaluate(cells, positions)
        if backend() == "numpy":
            energies, forces, virials = (
                np.asarray(x, dtype=float) for x in (energies, forces, virials)
            )
        # the composition shifts are large and constant: added in the dtype of
        # the backend (float64), not that of the model
        energies = energies + self._shift
        results = [
            (energies[b], forces[b], virials[b], "") for b in range(len(energies))
        ]
        return results if batched else results[0]

    def _compute_with(self, index, cell, pos):
        """Evaluates a structure with the calculator of the position `index`
        in a batch, whose neighbor list follows that structure."""

        while len(self._calculators) <= index:
            self._calculators.append(self._new_calculator())
        # the calculator takes angstrom, with the cell vectors as rows
        atoms = self.template_ase.copy()
        atoms.positions[:] = unit_to_user("length", "angstrom", pos.reshape(-1, 3))
        atoms.cell[:] = unit_to_user("length", "angstrom", cell.T)
        atoms.calc = self._calculators[index]

        energy = unit_to_internal(
            "energy", "electronvolt", atoms.get_potential_energy()
        )
        forces = unit_to_internal("force", "ev/ang", atoms.get_forces())
        if self.pbc.any():
            stress = atoms.get_stress(voigt=False)
            virial = unit_to_internal(
                "energy", "electronvolt", -stress * atoms.get_volume()
            )
        else:
            virial = np.zeros((3, 3))
        return energy, forces, virial, ""

    def _evaluate_batch(self, cells, positions):
        """The energies (without the composition shifts), forces and virials
        of a batch of structures, from their cells (i-PI's cell vectors as
        columns) and positions, in atomic units."""

        dtype = positions.dtype
        nbatch = len(positions)
        length = unit_to_user("length", "angstrom", 1.0)
        cells = (jnp.swapaxes(cells, 1, 2) * length).astype(self._dtype)
        if not self.pbc.any():
            cells = jnp.broadcast_to(jnp.eye(3, dtype=self._dtype), cells.shape)
        # the positions, with the dummy atom of pet-jax at the end
        positions = (positions.reshape(nbatch, -1, 3) * length).astype(self._dtype)
        positions = jnp.concatenate(
            [positions, jnp.zeros((nbatch, 1, 3), self._dtype)], axis=1
        )

        while len(self._neighbor_lists) < nbatch:
            self._neighbor_lists.append(self._new_neighbor_list())
        neighbors, pairs = zip(
            *(
                neighbor_list(p, c, self.pbc)
                for neighbor_list, p, c in zip(self._neighbor_lists, positions, cells)
            )
        )
        neighbors = jax.tree.map(lambda *x: jnp.stack(x), *neighbors)
        energy, forces, virial, selected = jax.vmap(self._evaluate_one)(
            cells, positions, neighbors
        )
        jax.debug.callback(self._check_overflow, jnp.stack(pairs).any(), selected.any())

        energy = unit_to_internal("energy", "electronvolt", energy.astype(dtype))
        forces = unit_to_internal("force", "ev/ang", forces.astype(dtype))
        virial = unit_to_internal("energy", "electronvolt", virial.astype(dtype))
        virial = (virial + jnp.swapaxes(virial, 1, 2)) * 0.5
        return energy, forces.reshape(nbatch, -1), virial

    def _evaluate_one(self, cell, positions, neighbors):
        """The energy, forces and virial of a structure in eV and angstrom,
        from its cell (vectors as rows), positions (with the dummy atom at the
        end) and neighbor list, and whether the model selects more neighbors
        than the lists can hold."""

        natoms = self._natoms
        structure = {
            "positions": positions,
            "cell": cell,
            "atomic_numbers": jnp.asarray(self._numbers),
            "atom_mask": jnp.arange(natoms + 1) < natoms,
            "k_sel_sizer": jnp.zeros(self._k_sel, dtype=bool),
            **neighbors,
        }
        result = self._predict(self._params, structure)

        forces = result["forces"][:natoms]
        if self.non_conservative:
            # the net force of the direct forces is removed, as pet-jax does
            forces = forces - forces.mean(axis=0)
        if self.pbc.any():
            virial = -result["stress"]
        else:
            virial = jnp.zeros((3, 3), dtype=cell.dtype)
        return result["energy"], forces, virial, result["overflow"]

    def _check_overflow(self, pairs, selected):
        """Stops the simulation if an atom has more pairs within the cutoff
        than the neighbor lists can hold, or if the model selects more
        neighbors than the size fixed at the start."""

        if pairs:
            raise RuntimeError(
                "petjax: an atom has more pairs within the cutoff than the neighbor "
                f"lists can hold ({self._max_neighbors}): increase pair_margin"
            )
        if selected:
            raise RuntimeError(
                "petjax: the model selects more neighbors than the neighbor lists "
                "can hold: increase extra_neighbors"
            )
