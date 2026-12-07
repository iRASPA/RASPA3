from typing import overload
import collections.abc
import enum

class SimulationBox:
    """
    Represent simulation-cell geometry used by RASPA.

    The box can be rectangular (orthorhombic) or fully triclinic, depending on
    whether only edge lengths or both lengths and angles are provided.
    """

    class SimulationBoxType(enum.IntEnum):
        """Supported simulation-box geometry types."""

        RECTANGULAR: int = 0
        TRICLINIC: int = 1

    @overload
    def __init__(self, a: float, b: float, c: float) -> None:
        ...
        """
        Initialize a rectangular simulation box from edge lengths.

        Args:
            a: ``a`` edge length of the unit cell.
            b: ``b`` edge length of the unit cell.
            c: ``c`` edge length of the unit cell.
        """

    @overload
    def __init__(self, a: float, b: float, c: float, alpha: float, beta: float, gamma: float) -> None:
        ...
        """
        Initialize a triclinic simulation box from lengths and angles.

        Args:
            a: ``a`` edge length of the unit cell.
            b: ``b`` edge length of the unit cell.
            c: ``c`` edge length of the unit cell.
            alpha: Angle (degrees) between ``b`` and ``c``.
            beta: Angle (degrees) between ``a`` and ``c``.
            gamma: Angle (degrees) between ``a`` and ``b``.
        """

    @overload
    def __init__(
        self,
        a: float,
        b: float,
        c: float,
        alpha: float,
        beta: float,
        gamma: float,
        type: "SimulationBox.SimulationBoxType",
    ) -> None:
        ...
        """
        Initialize a simulation box from lengths, angles (degrees) and its type.

        A box whose angles are not 90 degrees can not be ``RECTANGULAR``.
        """

    @overload
    def __init__(
        self, cell: collections.abc.Sequence[collections.abc.Sequence[float]], type: "SimulationBox.SimulationBoxType"
    ) -> None:
        ...
        """
        Initialize a simulation box from its cell, given as the three box
        vectors a, b and c (each a sequence of three numbers), and its type.

        A cell with off-diagonal elements can not be ``RECTANGULAR``; a cell
        without volume, or with a value that is not finite, is refused.
        """

    @property
    def volume(self) -> float:
        """Return the simulation-box volume."""
        ...

    @property
    def length_a(self) -> float:
        """The length of the first cell vector [Angstrom]."""
        ...

    @property
    def length_b(self) -> float:
        """The length of the second cell vector [Angstrom]."""
        ...

    @property
    def length_c(self) -> float:
        """The length of the third cell vector [Angstrom]."""
        ...

    @property
    def type(self) -> "SimulationBox.SimulationBoxType":
        """Whether the box is rectangular or triclinic."""
        ...
