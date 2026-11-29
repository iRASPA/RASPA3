from raspalib.widom_data import *

class PropertyWidom:
    """
    Configure and access Widom-insertion sampling results in RASPA.
    """

    def result(self) -> tuple[float, float]:
        """Return the average Rosenbluth weight and its error."""
        ...

    def chemical_potential_result(self, temperature: float) -> tuple[WidomData, WidomData]:
        """Return Widom chemical-potential aggregates at a given temperature.

        Args:
            temperature: Temperature used to convert Widom statistics.

        Returns:
            Pair of :class:`WidomData` aggregates for chemical potential.
        """
        ...

    def fugacity_result(self, temperature: float) -> tuple[float, float]:
        """Return fugacity derived from Widom statistics at a temperature.

        Args:
            temperature: Temperature used to convert Widom statistics.

        Returns:
            The fugacity in Pascal and its error.
        """
        ...


class PropertyGibbsWidom:
    """
    Widom-insertion sampling results of a box of fluctuating volume and
    composition (Gibbs ensemble). Owned by the component; not constructed
    from Python.
    """

    def result(self) -> tuple[float, float]:
        """Return the average Rosenbluth weight and its error."""
        ...

    def chemical_potential_result(self, temperature: float) -> tuple[WidomData, WidomData]:
        """Return the chemical potential terms and their errors [K]."""
        ...

    def fugacity_result(self, temperature: float) -> tuple[float, float]:
        """Return the fugacity in Pascal and its error."""
        ...


