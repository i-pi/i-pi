import numpy as np
from ipi.utils.io import read_file_raw
from ipi.utils.units import unit_to_internal


class AutocorrelationAccumulator:
    """
    Accumulates the autocorrelation function (and its transform) of a vector
    quantity, e.g. the velocities, from frames that are added one at a time.
    The ACF is summed over the Cartesian components and averaged over the atoms,
    and is computed over blocks of frames that are used to estimate the error.

    :param maximum_lag: maximum lag to compute the ACF for, in stored frames
    :param timestep: the time between two calls to `add`, in atomic units
    :param stride: only one frame every `stride` is stored, starting from
        the first, so that the lag times are multiples of `stride*timestep`
    :param block_length: number of stored frames in the blocks used for averaging
    :param length_zeropadding: pad with these many zeros to increase resolution
    :param spectral_windowing: window function to smoothen FT
    :param compute_derivative: bool (default false) whether to compute derivative ACF
    """

    def __init__(
        self,
        maximum_lag,
        timestep=1.0,
        stride=1,
        block_length=None,
        length_zeropadding=0,
        spectral_windowing="none",
        compute_derivative=False,
    ):
        self.mlag = maximum_lag or 100
        self.bsize = block_length or (2 * self.mlag + 1)
        self.npad = length_zeropadding
        self.stride = stride
        self.der = compute_derivative

        # checks for errors
        if self.mlag <= 0:
            raise ValueError("MAXIMUM_LAG should be a non-negative integer.")
        if self.npad < 0:
            raise ValueError("LENGTH_ZEROPADDING should be a non-negative integer.")
        if self.bsize < 2 * self.mlag:
            if self.bsize == -1:
                self.bsize = 2 * self.mlag
            else:
                raise ValueError(
                    "LENGTH_BLOCK should be greater than or equal to 2 * MAXIMUM_LAG."
                )

        mlag, npad = self.mlag, self.npad
        self.dt = timestep * stride
        self.time = np.arange(mlag + 1) * self.dt
        self.omega = (
            np.arange(2 * (mlag + npad))
            / float(2 * (mlag + npad))
            * (2 * np.pi / self.dt)
        )
        self.fvvacf = np.zeros_like(self.omega)
        self.fvvacf2 = np.zeros_like(self.omega)
        self.vvacf = np.zeros_like(self.time)
        self.vvacf2 = np.zeros_like(self.time)

        # selects window function for fft.
        windows = {
            "none": np.ones,
            "cosine-hanning": np.hanning,
            "cosine-hamming": np.hamming,
            "cosine-blackman": np.blackman,
            "triangle-bartlett": np.bartlett,
        }
        self.win = windows[spectral_windowing](2 * mlag + 1)

        self.data = None
        self.ncalls = 0
        self.nframes = 0
        self.nblocks = 0

    def add(self, frame):
        """Adds a frame, an array of shape (natoms, 3), and processes
        the block of stored frames when it is complete."""

        self.ncalls += 1
        if (self.ncalls - 1) % self.stride != 0:
            return

        frame = np.asarray(frame)
        if self.data is None:
            self.data = np.zeros((self.bsize,) + frame.shape, float)
        self.data[self.nframes] = frame
        self.nframes += 1
        if self.nframes < self.bsize:
            return
        self.nframes = 0

        data, dt, mlag = self.data, self.dt, self.mlag
        if self.der:
            data = np.gradient(data, axis=0) / dt

        # Computes the Fourier transform of the data, padded with zeros
        # so that the correlation does not wrap around the block.
        fdata = np.fft.rfft(data, 2 * self.bsize, axis=0)

        # Computes the Fourier transform of the vvac applying the convolution theorem.
        tfvvacf = fdata * np.conjugate(fdata)

        # Averages over all species and sums over the x,y,z directions. Also multiplies with the time step and a prefactor of (2pi)^-1.
        mfvvacf = 3.0 * np.real(np.mean(tfvvacf, axis=(1, 2))) * dt / (2 * np.pi)

        # Computes the inverse Fourier transform to get the vvac, and
        # divides by the number of pairs of frames that contribute to each lag.
        mvvacf = np.fft.irfft(mfvvacf)[: mlag + 1] / (self.bsize - np.arange(mlag + 1))

        # Applies window in one direction and pads the vvac with zeroes.
        mpvvacf = np.append(mvvacf * self.win[mlag:], np.zeros(self.npad))

        # Recomputes the Fourier transform assuming the data is an even function of time.
        mfpvvacf = np.fft.hfft(mpvvacf)

        # Accumulates the (f)acfs and their squares.
        self.fvvacf += mfpvvacf
        self.fvvacf2 += mfpvvacf**2
        self.vvacf += mvvacf
        self.vvacf2 += mvvacf**2

        self.nblocks += 1

    def results(self):
        """Returns the lag times, the block average of the ACF and its error,
        the frequencies, the transform of the ACF and its error."""

        fvvacf = self.fvvacf / self.nblocks
        fvvacf_err = np.sqrt(self.fvvacf2 / self.nblocks - fvvacf**2)
        vvacf = self.vvacf / self.nblocks
        vvacf_err = np.sqrt(self.vvacf2 / self.nblocks - vvacf**2)

        return self.time, vvacf, vvacf_err, self.omega, fvvacf, fvvacf_err


def compute_acf_xyz(
    input_file,
    maximum_lag,
    block_length=None,
    length_zeropadding=0,
    spectral_windowing="none",
    labels=["*"],
    atom_mask=None,
    timestep=1.0,
    time_units="atomic_unit",
    skip=0,
    compute_derivative=False,
):
    """
    Helper functions to compute autocorrelation functions (and their transform)
    from an xyz-formatted input (so these are "vectorial" ACFs summed over all
    atoms and Cartesian coordinates).

    :param input_file: name of the file holding the xyz-formatted trajectory
    :param maximum_lag: maximum lag time to compute ACF for
    :param block_length: length of trajectory blocks used for averaging
    :param length_zeropadding: pad with these many zeros to increase resolution
    :param spectral_windowing: window function to smoothen FT
    :param labels: list of (space separated) atom labels to include, "*" for all
    :param atom_mask: None, or a list of 0 and 1 to act as masks for selecting atoms
    :param timestep: the time step between two frames
    :param time_units: string providing the units of time given
    :param skip: how many frames to skip before starting accumulating ACF
    :param compute_derivative: bool (default false) whether to compute derivative ACF
    """
    # reads one frame.
    ff = open(input_file)
    rr = read_file_raw("xyz", ff)
    ff.close()

    # stores the indices of the "chosen" atoms.
    ndof = len(rr["data"])
    if atom_mask is None:
        if "*" in labels:
            labelbool = np.ones(ndof // 3, bool)
        else:
            labelbool = np.zeros(ndof // 3, bool)
            for l in labels:
                labelbool = np.logical_or(labelbool, rr["names"] == l)
    else:
        labelbool = atom_mask

    acf = AutocorrelationAccumulator(
        maximum_lag,
        timestep=unit_to_internal("time", time_units, timestep),
        block_length=block_length,
        length_zeropadding=length_zeropadding,
        spectral_windowing=spectral_windowing,
        compute_derivative=compute_derivative,
    )

    ff = open(input_file)
    # Skips the first skip frames
    for x in range(skip):
        rr = read_file_raw("xyz", ff)

    while True:
        try:
            rr = read_file_raw("xyz", ff)
            acf.add(rr["data"].reshape((ndof // 3, 3))[labelbool])
        except EOFError:
            break
    ff.close()

    return acf.results()
