import collections.abc

class MeanSquaredDisplacementData:
    """One point of a mean-squared displacement: its time, the values (``xyz``: the total, ``x``, ``y``, ``z``:
    the components) and the number of samples it is the average of."""

    @property
    def time(self) -> float: ...
    @property
    def xyz(self) -> float: ...
    @property
    def x(self) -> float: ...
    @property
    def y(self) -> float: ...
    @property
    def z(self) -> float: ...
    @property
    def number_of_samples(self) -> float: ...


class PropertyMeanSquaredDisplacement:
    """
    Configure and access mean-squared-displacement sampling in RASPA.

    This property tracks MSD evolution and exposes sampled time/displacement
    series used for diffusion analysis.
    """

    def __init__(self,
                 sample_every: int,
                 write_every: int | None = None,
                 number_of_block_elements_msd: int = 25) -> None:
        ...
        """
        Initialize a :class:`PropertyMeanSquaredDisplacement`.

        Args:
            sample_every: Sampling interval in cycles.
            write_every: Optional output-write interval in cycles.
            number_of_block_elements_msd: Number of elements per block of the order-N algorithm.
        """

    def result(self) -> list[list["MeanSquaredDisplacementData"]]:
        """Return, per component, the points of the mean-squared displacement.

        Each point (``MeanSquaredDisplacementData``) carries its time, the
        displacements (``xyz``, ``x``, ``y``, ``z``) and its number of samples.
        """
        ...

