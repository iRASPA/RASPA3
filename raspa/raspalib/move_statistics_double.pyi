class MoveStatisticsDouble:
    """
    Track Monte Carlo move statistics for scalar-valued move metrics.

    This container stores accepted/constructed counters, running totals, and
    adaptive bounds/targets used during move-step tuning.
    """

    # (no constructor: the objects are made by the library)

    @property
    def accepted(self) -> float:
        """Return the accepted value/count in the current window."""
        ...

    @property
    def all_counts(self) -> int:
        """Return the total number of attempted updates counted."""
        ...

    @property
    def constructed(self) -> float:
        """Return the constructed/proposed value/count in the current window."""
        ...

    @property
    def counts(self) -> float:
        """Return the number of samples in the current averaging window."""
        ...

    @property
    def lower_limit(self) -> float:
        """Return the lower adaptive bound for the move parameter."""
        ...

    @lower_limit.setter
    def lower_limit(self, arg0: float) -> None:
        """Set the lower adaptive bound for the move parameter.

        ``ValueError`` when it is not finite, negative, or the lower bound is above the upper one
        (:meth:`set_limits` sets the two together)."""
        ...

    @property
    def max_change(self) -> float:
        """Return the maximum allowed parameter change per adaptation step."""
        ...

    @max_change.setter
    def max_change(self, arg0: float) -> None:
        """Set the maximum allowed parameter change per adaptation step.

        ``ValueError`` when it is not finite or negative."""
        ...

    @property
    def target_acceptance(self) -> float:
        """Return the target acceptance ratio for adaptive tuning."""
        ...

    @target_acceptance.setter
    def target_acceptance(self, arg0: float) -> None:
        """Set the target acceptance ratio for adaptive tuning.

        ``ValueError`` when it is not above 0 and at most 1."""
        ...

    @property
    def total_accepted(self) -> float:
        """Return cumulative accepted value/count over the full run."""
        ...

    @property
    def total_constructed(self) -> float:
        """Return cumulative constructed/proposed value/count over the full run."""
        ...

    @property
    def total_counts(self) -> float:
        """Return cumulative number of samples over the full run."""
        ...

    @property
    def upper_limit(self) -> float:
        """Return the upper adaptive bound for the move parameter."""
        ...

    @upper_limit.setter
    def upper_limit(self, arg0: float) -> None:
        """Set the upper adaptive bound for the move parameter.

        ``ValueError`` when it is not finite, negative, or the lower bound is above the upper one
        (:meth:`set_limits` sets the two together)."""
        ...

    def set_limits(self, lower_limit: float, upper_limit: float) -> None:
        """Set the two limits of the maximum change together, where the order of setting them one by one matters."""
        ...
