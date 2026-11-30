import collections.abc
from raspalib.enthalpy_of_adsorption_data import *

class PropertyEnthalpy():
    """
    Configure and access enthalpy-related sampling in RASPA.

    This property exposes paired enthalpy-of-adsorption results as
    :class:`EnthalpyOfAdsorptionData` objects.
    """

    def __init__(
        self,
        number_of_blocks: int,
        number_of_components: int
    ) -> None:
        ...
        """
        Initialize a :class:`PropertyEnthalpy`.

        Args:
            number_of_blocks: Number of blocks used for block averaging.
            number_of_components: Number of components the property holds terms for. A System keeps
                one per swappable component (none in a closed ensemble), not one per component.
        """

    def result(self, ideal_gas_energies: collections.abc.Sequence[float] = ()) -> list[tuple[float, float]]:
        """Return the enthalpy of adsorption [K] of each swappable component and its error.

        Args:
            ideal_gas_energies: The average intramolecular energy [K] of an isolated
                molecule of each swappable component, which is subtracted (needed
                for flexible molecules).

        Returns:
            One ``(value, error)`` pair per swappable component; empty where the
            enthalpy is undefined.
        """
        ...

