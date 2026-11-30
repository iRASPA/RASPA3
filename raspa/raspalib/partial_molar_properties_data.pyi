import collections.abc

class PartialMolarPropertiesData():
    """
    Store partial molar properties reported by RASPA.

    Holds, per swappable component, the partial molar internal energy and the
    partial molar volume obtained from energy(volume)-particle fluctuations.
    """

    def __init__(
        self,
        number_of_components: int
    ) -> None:
        ...
        """
        Initialize a :class:`PartialMolarPropertiesData`.

        Args:
            number_of_components: Number of (swappable) components.
        """

    @property
    def partial_molar_energy(self) -> collections.abc.Sequence[float]:
        """Return the partial molar internal energy per component.

        In Kelvin for the data returned by
        :meth:`PropertyPartialMolarProperties.average_properties` (which converts it);
        an object made directly holds what was put in it."""
        ...

    @property
    def partial_molar_volume(self) -> collections.abc.Sequence[float]:
        """Return the partial molar volume per component (Angstrom^3)."""
        ...
