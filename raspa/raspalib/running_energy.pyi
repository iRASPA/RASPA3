class RunningEnergy:
    """
    Provide per-sample running energy terms reported by RASPA.

    The terms are in internal units (10 J/mol), from the methods and the attributes alike; ``repr`` prints them in
    Kelvin.
    """

    # (no constructor: the objects are made by the library)
    def conserved_energy(self) -> float:
        """Return the conserved total energy."""
        ...

    def potential_energy(self) -> float:
        """Return the potential-energy contribution."""
        ...

    def kinetic_energy(self) -> float:
        """Return the total kinetic-energy contribution."""
        ...

    def translational_kinetic_energy(self) -> float:
        """Return the translational kinetic-energy contribution."""
        ...

    def rotational_kinetic_energy(self) -> float:
        """Return the rotational kinetic-energy contribution."""
        ...

    def thermostat_energy(self) -> float:
        """Return the thermostat energy contribution."""
        ...

    def coulomb_energy(self) -> float:
        """Return the Coulomb (electrostatic) energy contribution."""
        ...

    def van_der_waals_energy(self) -> float:
        """Return the Van der Waals energy contribution."""
        ...
    molecule_molecule_vdw: float
    """The Van der Waals energy between the molecules."""
    framework_molecule_vdw: float
    """The Van der Waals energy between the framework and the molecules."""
