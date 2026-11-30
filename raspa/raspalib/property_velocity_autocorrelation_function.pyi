import collections.abc

class VelocityAutoCorrelationFunctionData:
    """One point of a velocity autocorrelation function: its time, the values (``xyz``: the total, ``x``, ``y``, ``z``:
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


class PropertyVelocityAutoCorrelationFunction:
    """
    Configure and access velocity-autocorrelation sampling in RASPA.

    This property accumulates VACF data used for transport-property analysis.
    """

    def __init__(self,
                 number_of_buffers_vacf: int,
                 buffer_length_vacf: int,
                 sample_every: int,
                 write_every: int | None = None) -> None:
        ...
        """
        Initialize a :class:`PropertyVelocityAutoCorrelationFunction`.

        Args:
            number_of_buffers_vacf: Number of VACF buffers.
            buffer_length_vacf: Length of each VACF buffer.
            sample_every: Sampling interval in cycles.
            write_every: Optional output-write interval in cycles.
        """

    def result(self) -> list[list["VelocityAutoCorrelationFunctionData"]]:
        """Return, per component, the points of the velocity autocorrelation function.

        Each point (``VelocityAutoCorrelationFunctionData``) carries its time,
        the correlations (``xyz``, ``x``, ``y``, ``z``) and its number of samples.
        """
        ...

