import collections.abc
from raspalib.atom import Atom
from raspalib.simulation_box import SimulationBox


class RandomNumber:
    """A random-number generator with a seed."""

    def __init__(self, seed: int = 12) -> None: ...


class CIFReader:
    """Helpers for crystallographic input."""

    @staticmethod
    def expand_defined_atoms_to_unit_cell(
        simulation_box: SimulationBox,
        space_group_hall_number: int,
        defined_atoms: collections.abc.Sequence[Atom],
        symmetry_operation_strings: collections.abc.Sequence[str] = [],
    ) -> list[Atom]:
        """Expand the atoms of the asymmetric unit to the unit cell.

        The symmetry operations the file lists, when given, are those of the setting its
        coordinates are written in, which the Hall number alone does not keep.
        """
        ...
