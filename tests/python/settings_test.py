"""The settings of Monte Carlo and molecular dynamics that are made on the objects of a simulation.

The probabilities of all moves, the mole fraction and the type of a component, the charge method of a force field,
the ensemble and the barostat of molecular dynamics, the averages of the temperature and the box, restarting from a
binary restart file, and the number of threads.

A setting of a force field or a component is made before the object is handed on: a component and a system keep
their own copy of what they are constructed with.

Run with pytest, or with the standard library:

    python -m unittest discover -s tests/python -p "*_test.py"
"""

import ast
import math
import os
import pathlib
import re
import tempfile
import unittest

os.environ.setdefault("RASPALIB_QUIET", "1")

import raspalib

from driver_systems_test import average_energy, co2_force_field, co2_system, translation_counts


def methane_force_field() -> raspalib.ForceField:
    # CH4: M. G. Martin et al., J. Chem. Phys. 2001, 114, 7174-7181
    return raspalib.ForceField(
        pseudo_atoms=[
            raspalib.PseudoAtom(name="CH4", framework_type=False, mass=16.04246, charge=0.0, atomic_number=6)
        ],
        parameters=[raspalib.VDWParameters(158.5, 3.72)],
        mixing_rule=raspalib.ForceField.MixingRule.LORENTZ_BERTHELOT,
        cutoff_framework_vdw=12.0,
        cutoff_molecule_vdw=12.0,
        cutoff_coulomb=12.0,
        shifted=True,
        tail_corrections=False,
        use_charge=False,
    )


def methane(
    force_field: raspalib.ForceField, name: str, move_probabilities: raspalib.MCMoveProbabilities
) -> raspalib.Component:
    return raspalib.Component(
        force_field=force_field,
        component_name=name,
        critical_temperature=190.564,
        critical_pressure=4599200.0,
        acentric_factor=0.01142,
        defined_atoms=[raspalib.Atom(position=(0.0, 0.0, 0.0), charge=0.0, type=0)],
        number_of_blocks=5,
        number_of_lambda_bins=21,
        particle_probabilities=move_probabilities,
        fugacity_coefficient=1.0,
        thermodynamic_integration=False,
    )


def methane_box(
    components: list[raspalib.Component],
    number_of_molecules: list[int],
    pressure: float | None = None,
    system_probabilities: raspalib.MCMoveProbabilities | None = None,
) -> raspalib.System:
    return raspalib.System(
        force_field=methane_force_field(),
        simulation_box=raspalib.SimulationBox(a=30.0, b=30.0, c=30.0),
        has_external_field=False,
        external_temperature=300.0,
        external_pressure=pressure,
        framework_components=None,
        components=components,
        initial_number_of_molecules=number_of_molecules,
        number_of_blocks=5,
        system_probabilities=system_probabilities or raspalib.MCMoveProbabilities(),
    )


class MoveProbabilities(unittest.TestCase):
    def test_every_move_has_a_keyword(self):
        for move in raspalib.Move.Types:
            keyword = move.name.lower() + "_probability"
            probabilities = raspalib.MCMoveProbabilities(**{keyword: 0.25})
            self.assertEqual(probabilities[move], 0.25, keyword)
            others = [other for other in raspalib.Move.Types if other != move]
            self.assertTrue(all(probabilities[other] == 0.0 for other in others), keyword)

    def test_the_keywords_of_the_notebooks_reach_their_moves(self):
        types = raspalib.Move.Types
        probabilities = raspalib.MCMoveProbabilities(
            translation_probability=0.1,
            reinsertion_cbmc_probability=0.2,
            identity_change_probability=0.3,
            gibbs_volume_change_probability=0.4,
            gibbs_swap_cfcmc_probability=0.5,
            widom_probability=0.6,
            widom_cfcmc_probability=0.7,
            widom_cbcfcmc_probability=0.8,
            parallel_tempering_probability=0.9,
            hybrid_mc_probability=1.0,
        )
        self.assertEqual(probabilities[types.TRANSLATION], 0.1)
        self.assertEqual(probabilities[types.REINSERTION_CBMC], 0.2)
        self.assertEqual(probabilities[types.IDENTITY_CHANGE_CBMC], 0.3)
        self.assertEqual(probabilities[types.GIBBS_VOLUME], 0.4)
        self.assertEqual(probabilities[types.GIBBS_SWAP_CFCMC], 0.5)
        self.assertEqual(probabilities[types.WIDOM], 0.6)
        self.assertEqual(probabilities[types.WIDOM_CFCMC], 0.7)
        self.assertEqual(probabilities[types.WIDOM_CBCFCMC], 0.8)
        self.assertEqual(probabilities[types.PARALLEL_TEMPERING], 0.9)
        self.assertEqual(probabilities[types.HYBRID_MC], 1.0)
        self.assertEqual(probabilities[types.GIBBS_IDENTITY_CHANGE_CBMC], 0.0)

    def test_a_probability_is_set_and_read_by_its_move(self):
        probabilities = raspalib.MCMoveProbabilities()
        probabilities[raspalib.Move.Types.PIVOT] = 0.5
        probabilities.set_probability(raspalib.Move.Types.CRANKSHAFT, 0.25)
        self.assertEqual(probabilities.get_probability(raspalib.Move.Types.PIVOT), 0.5)
        self.assertEqual(probabilities[raspalib.Move.Types.CRANKSHAFT], 0.25)

    def test_what_is_refused(self):
        with self.assertRaises(TypeError):
            raspalib.MCMoveProbabilities(no_such_move_probability=1.0)
        with self.assertRaises(TypeError):
            raspalib.MCMoveProbabilities(widom_probability="often")
        with self.assertRaises(TypeError):
            raspalib.MCMoveProbabilities(0.5)
        with self.assertRaises(ValueError):
            raspalib.MCMoveProbabilities(widom_probability=-1.0)
        with self.assertRaises(ValueError):
            raspalib.MCMoveProbabilities()[raspalib.Move.Types.WIDOM] = -1.0

    def test_a_probability_that_is_not_finite_is_refused(self):
        # (an infinite probability was taken, and made every normalized probability of the table not a number)
        move = raspalib.Move.Types.TRANSLATION
        probabilities = raspalib.MCMoveProbabilities(translation_probability=0.5)
        for value in (math.inf, -math.inf, math.nan):
            with self.assertRaises(ValueError, msg=str(value)):
                raspalib.MCMoveProbabilities(translation_probability=value)
            with self.assertRaises(ValueError, msg=str(value)):
                probabilities[move] = value
            with self.assertRaises(ValueError, msg=str(value)):
                probabilities.set_probability(move, value)
        self.assertEqual(probabilities[move], 0.5)

    def test_the_move_probabilities_of_a_system_are_read_only(self):
        # The moves of a system are drawn through the tables of its components, which the constructor fills. A
        # volume move that was set to zero on the table of the system afterwards was still made, and changed the
        # volume of a system that reported no volume move: the write is refused.
        force_field = methane_force_field()
        system = raspalib.System(
            force_field=force_field,
            simulation_box=raspalib.SimulationBox(a=25.0, b=25.0, c=25.0),
            external_temperature=300.0,
            external_pressure=1.0e7,
            components=[methane(force_field, "CH4", raspalib.MCMoveProbabilities())],
            initial_number_of_molecules=[20],
            system_probabilities=raspalib.MCMoveProbabilities(volume_change_probability=1.0),
        )
        volume_change = raspalib.Move.Types.VOLUME_CHANGE
        table = system.mc_moves_probabilities
        self.assertIsInstance(table, raspalib.MCMoveProbabilities)
        self.assertEqual(table[volume_change], 1.0)
        self.assertEqual(table.get_probability(volume_change), 1.0)

        with self.assertRaises(ValueError):
            system.mc_moves_probabilities[volume_change] = 0.0
        with self.assertRaises(ValueError):
            system.mc_moves_probabilities.set_probability(volume_change, 0.0)
        with self.assertRaises(ValueError):
            system.mc_moves_probabilities.join(raspalib.MCMoveProbabilities(hybrid_mc_probability=1.0))
        self.assertEqual(system.mc_moves_probabilities[volume_change], 1.0)
        self.assertEqual(system.mc_moves_probabilities[raspalib.Move.Types.HYBRID_MC], 0.0)

        # what the table says is what is run: the volume changes
        mc = raspalib.MonteCarlo(number_of_cycles=10, systems=[system], random_seed=3)
        mc.run()
        self.assertNotEqual(system.simulation_box.volume, 15625.0)
        self.assertEqual(mc.systems[0].mc_moves_probabilities[volume_change], 1.0)
        with self.assertRaises(ValueError):
            mc.systems[0].mc_moves_probabilities[volume_change] = 0.0

        # a table that is read from a system is given to another one like any other
        copy = raspalib.System(
            force_field=force_field,
            simulation_box=raspalib.SimulationBox(a=25.0, b=25.0, c=25.0),
            external_temperature=300.0,
            external_pressure=1.0e7,
            components=[methane(force_field, "CH4", raspalib.MCMoveProbabilities())],
            initial_number_of_molecules=[20],
            system_probabilities=system.mc_moves_probabilities,
        )
        self.assertEqual(copy.mc_moves_probabilities[volume_change], 1.0)

    def test_the_widom_move_is_performed(self):
        moves = raspalib.MCMoveProbabilities(translation_probability=1.0, widom_probability=1.0)
        force_field = methane_force_field()
        system = methane_box([methane(force_field, "CH4", moves)], [40])
        mc = raspalib.MonteCarlo(
            number_of_cycles=100, number_of_initialization_cycles=50, systems=[system], random_seed=12
        )
        mc.run()

        statistics = system.components[0].mc_moves_statistics[raspalib.Move.Types.WIDOM]
        self.assertGreater(statistics.total_counts, 0)
        weight, _ = system.components[0].average_rosenbluth_weights.result()
        self.assertGreater(weight, 0.0)

    def test_a_multiple_try_swap_with_its_number_of_trial_molecules(self):
        moves = raspalib.MCMoveProbabilities(translation_probability=1.0, swap_multi_trial_cbmc_probability=1.0)
        force_field = methane_force_field()
        component = methane(force_field, "CH4", moves)
        component.number_of_trial_molecules = 4
        system = methane_box([component], [20], pressure=1.0e6)
        self.assertEqual(system.components[0].number_of_trial_molecules, 4)
        self.assertTrue(system.components[0].swappable)

        mc = raspalib.MonteCarlo(
            number_of_cycles=100, number_of_initialization_cycles=50, systems=[system], random_seed=12
        )
        mc.run()
        statistics = system.components[0].mc_moves_statistics[raspalib.Move.Types.SWAP_MULTI_TRIAL_CBMC]
        self.assertGreater(sum(statistics.total_counts), 0)


class ComponentSettings(unittest.TestCase):
    def test_the_mole_fractions_set_the_composition_of_a_mixture(self):
        # two components that differ in name only, in an empty box at a low pressure: the numbers of molecules
        # follow the mole fractions of the reservoir
        moves = raspalib.MCMoveProbabilities(translation_probability=0.5, swap_cbmc_probability=1.0)
        force_field = methane_force_field()
        first = methane(force_field, "CH4_a", moves)
        second = methane(force_field, "CH4_b", moves)
        first.mol_fraction = 0.25
        second.mol_fraction = 0.75
        system = methane_box([first, second], [0, 0], pressure=2.0e6)
        self.assertEqual([component.mol_fraction for component in system.components], [0.25, 0.75])

        mc = raspalib.MonteCarlo(
            number_of_cycles=4000, number_of_initialization_cycles=1000, systems=[system], random_seed=12
        )
        mc.run()

        loading, _ = system.average_loadings.result()
        number_first, number_second = loading.number_of_molecules
        self.assertGreater(number_first, 1.0)
        self.assertAlmostEqual(number_second / number_first, 3.0, delta=0.3)

    def test_settings_are_carried_into_the_system(self):
        force_field = co2_force_field()
        system = co2_system()
        component = system.components[0]

        component.type = raspalib.Component.Type.CATION
        component.pair_component = 0
        component.maximum_pair_distance = 6.0
        component.group_components = [0, 0]
        component.maximum_group_distance = 5.0
        component.identity_changes = [1]
        component.identity_switches = [1]
        component.gibbs_identity_changes = [1]
        component.tethered_proton_hop_sites = [[(0.0, 0.0, 0.0), (0.5, 0.5, 0.5)]]
        component.ideal_gas_rosenbluth_weight = 1.0
        component.ideal_gas_rosenbluth_weight_tolerance = 0.01
        component.ideal_gas_energy = 250.0
        component.starting_bead = 1
        component.pivot_randomization_fraction = 0.4
        component.pivot_cbmc_randomization_fraction = 0.6
        component.pivot_cbmc_number_of_trial_angles = 6
        component.crankshaft_randomization_fraction = 0.3
        component.crankshaft_max_segment_size = 3
        component.concerted_rotation_randomization_fraction = 0.1
        component.bead_flip_randomization_fraction = 0.7

        copy = raspalib.System(
            force_field=force_field,
            simulation_box=raspalib.SimulationBox(a=30.0, b=30.0, c=30.0),
            external_temperature=300.0,
            components=[component],
            initial_number_of_molecules=[5],
        ).components[0]

        self.assertEqual(copy.type, raspalib.Component.Type.CATION)
        self.assertEqual(copy.pair_component, 0)
        self.assertEqual(copy.maximum_pair_distance, 6.0)
        self.assertEqual(copy.group_components, [0, 0])
        self.assertEqual(copy.maximum_group_distance, 5.0)
        self.assertEqual(copy.identity_changes, [1])
        self.assertEqual(copy.identity_switches, [1])
        self.assertEqual(copy.gibbs_identity_changes, [1])
        self.assertEqual(copy.tethered_proton_hop_sites, [[(0.0, 0.0, 0.0), (0.5, 0.5, 0.5)]])
        self.assertEqual(copy.ideal_gas_rosenbluth_weight, 1.0)
        self.assertEqual(copy.ideal_gas_rosenbluth_weight_tolerance, 0.01)
        self.assertAlmostEqual(copy.ideal_gas_energy, 250.0)
        self.assertEqual(copy.starting_bead, 1)
        self.assertEqual(copy.pivot_randomization_fraction, 0.4)
        self.assertEqual(copy.pivot_cbmc_randomization_fraction, 0.6)
        self.assertEqual(copy.pivot_cbmc_number_of_trial_angles, 6)
        self.assertEqual(copy.crankshaft_randomization_fraction, 0.3)
        self.assertEqual(copy.crankshaft_max_segment_size, 3)
        self.assertEqual(copy.concerted_rotation_randomization_fraction, 0.1)
        self.assertEqual(copy.bead_flip_randomization_fraction, 0.7)
        self.assertEqual(copy.critical_temperature, 304.1282)
        self.assertEqual(copy.critical_pressure, 7377300.0)
        self.assertEqual(copy.acentric_factor, 0.22394)

    def test_none_clears_what_is_optional(self):
        component = co2_system().components[0]
        for name in (
            "pair_component",
            "maximum_pair_distance",
            "maximum_group_distance",
            "ideal_gas_rosenbluth_weight",
            "ideal_gas_rosenbluth_weight_tolerance",
            "ideal_gas_energy",
            "fugacity_coefficient",
        ):
            setattr(component, name, 1)
            self.assertIsNotNone(getattr(component, name), name)
            setattr(component, name, None)
            self.assertIsNone(getattr(component, name), name)

    def test_what_is_refused(self):
        component = co2_system().components[0]
        for name, value in (
            ("mol_fraction", -0.1),
            ("fugacity_coefficient", 0.0),
            ("starting_bead", 3),
            ("number_of_trial_molecules", 0),
            ("pivot_cbmc_number_of_trial_angles", 0),
            ("crankshaft_max_segment_size", 0),
            ("pivot_randomization_fraction", 1.5),
            ("bead_flip_randomization_fraction", -0.5),
            ("ideal_gas_rosenbluth_weight_tolerance", 0.0),
        ):
            with self.assertRaises(ValueError, msg=name):
                setattr(component, name, value)

    def test_a_setting_that_is_not_finite_is_refused(self):
        # (an infinite mole fraction was taken, and so was every value of the two that had no check at all)
        component = co2_system().components[0]
        component.ideal_gas_energy = 250.0
        before = (component.mol_fraction, component.ln_partition_function, component.ideal_gas_energy)
        for name in ("mol_fraction", "ln_partition_function", "ideal_gas_energy", "pivot_randomization_fraction"):
            for value in (math.inf, -math.inf, math.nan):
                with self.assertRaises(ValueError, msg=f"{name} = {value}"):
                    setattr(component, name, value)
        self.assertEqual(
            (component.mol_fraction, component.ln_partition_function, component.ideal_gas_energy), before
        )
        # a partition function and an energy of the isolated molecule may have either sign
        component.ln_partition_function = -3.5
        self.assertEqual(component.ln_partition_function, -3.5)
        component.ideal_gas_energy = -250.0
        self.assertAlmostEqual(component.ideal_gas_energy, -250.0)

    def test_an_atom_has_a_finite_position_charge_and_scaling(self):
        for value in (math.inf, math.nan):
            with self.assertRaises(ValueError, msg=str(value)):
                raspalib.Atom(position=(0.0, value, 0.0))
            with self.assertRaises(ValueError, msg=str(value)):
                raspalib.Atom(position=(0.0, 0.0, 0.0), charge=value)
            with self.assertRaises(ValueError, msg=str(value)):
                raspalib.Atom(position=(0.0, 0.0, 0.0), scaling=value)
        atom = raspalib.Atom(position=(1.0, 2.0, 3.0), charge=0.5)
        for value in (math.inf, math.nan):
            with self.assertRaises(ValueError, msg=str(value)):
                atom.position = (value, 0.0, 0.0)
            with self.assertRaises(ValueError, msg=str(value)):
                atom.charge = value
        self.assertEqual((tuple(atom.position), atom.charge), ((1.0, 2.0, 3.0), 0.5))
        atom.position = (4.0, 5.0, 6.0)
        atom.charge = -0.5
        self.assertEqual((tuple(atom.position), atom.charge), ((4.0, 5.0, 6.0), -0.5))

    def test_a_component_is_made_of_finite_numbers(self):
        force_field = methane_force_field()
        constants = dict(critical_temperature=190.564, critical_pressure=4599200.0, acentric_factor=0.01142)

        def component(**keywords) -> raspalib.Component:
            return raspalib.Component(
                force_field=force_field,
                component_name="CH4",
                defined_atoms=[raspalib.Atom(position=(0.0, 0.0, 0.0), charge=0.0, type=0)],
                **{**constants, **keywords},
            )

        for keyword in (
            "critical_temperature",
            "critical_pressure",
            "acentric_factor",
            "intra_14_van_der_waals_scaling",
            "intra_14_charge_charge_scaling",
        ):
            for value in (math.inf, math.nan):
                with self.assertRaises(ValueError, msg=f"{keyword} = {value}"):
                    component(**{keyword: value})
        # no critical constants is no equation of state (an ideal gas), and an acentric factor may be negative
        ideal = component(critical_temperature=0.0, critical_pressure=0.0, acentric_factor=-0.2)
        self.assertEqual(ideal.acentric_factor, -0.2)

    def test_the_statistics_of_a_move_take_finite_settings(self):
        # the maximum change of a move, the acceptance it is tuned to and the limits of the tuning: one number for
        # a move and three for a move along x, y and z
        statistics = co2_system().components[0].mc_moves_statistics
        along_axes = statistics[raspalib.Move.Types.TRANSLATION]
        single = statistics[raspalib.Move.Types.VOLUME_CHANGE]
        self.assertIsInstance(along_axes, raspalib.MoveStatisticsDouble3)
        self.assertIsInstance(single, raspalib.MoveStatisticsDouble)
        for name in ("max_change", "target_acceptance", "lower_limit", "upper_limit"):
            for value in (math.inf, math.nan):
                with self.assertRaises(ValueError, msg=f"{name} = {value}"):
                    setattr(single, name, value)
                with self.assertRaises(ValueError, msg=f"{name} = (1.0, {value}, 1.0)"):
                    setattr(along_axes, name, (1.0, value, 1.0))
            setattr(single, name, 0.25)
            self.assertEqual(getattr(single, name), 0.25)
            setattr(along_axes, name, (0.25, 0.5, 0.75))
            self.assertEqual(tuple(getattr(along_axes, name)), (0.25, 0.5, 0.75))

    def test_the_statistics_of_a_move_take_settings_that_can_be_tuned(self):
        # the acceptance is divided by its target, the step is clamped between the limits, and a step has a size
        statistics = co2_system().components[0].mc_moves_statistics
        along_axes = statistics[raspalib.Move.Types.TRANSLATION]
        single = statistics[raspalib.Move.Types.VOLUME_CHANGE]
        single.set_limits(0.5, 2.0)
        along_axes.set_limits(lower_limit=(0.1, 0.2, 0.3), upper_limit=(1.0, 2.0, 0.3))
        self.assertEqual((single.lower_limit, single.upper_limit), (0.5, 2.0))
        self.assertEqual(along_axes.upper_limit, (1.0, 2.0, 0.3))
        refused = {
            "target_acceptance": (0.0, -0.5, 1.5),
            "max_change": (-0.1,),
            "lower_limit": (-0.1, 3.0),
            "upper_limit": (-0.1, 0.01),
        }
        for name, values in refused.items():
            for value in values:
                for settings, given in ((single, value), (along_axes, (0.5, value, 0.5))):
                    before = getattr(settings, name)
                    with self.assertRaises(ValueError, msg=f"{name} = {given}"):
                        setattr(settings, name, given)
                    self.assertEqual(getattr(settings, name), before)
        with self.assertRaises(ValueError):
            single.set_limits(2.0, 1.0)
        # above both limits, in one step
        single.set_limits(3.0, 4.0)
        self.assertEqual((single.lower_limit, single.upper_limit), (3.0, 4.0))


class BlockingPockets(unittest.TestCase):
    def test_a_sphere_has_finite_numbers_and_a_radius_that_is_not_negative(self):
        # a negative radius was squared into a sphere of that size, and one that is no number blocked every move
        def component(**settings) -> raspalib.Component:
            return raspalib.Component(
                force_field=methane_force_field(),
                component_name="CH4",
                critical_temperature=190.564,
                critical_pressure=4599200.0,
                acentric_factor=0.01142,
                defined_atoms=[raspalib.Atom(position=(0.0, 0.0, 0.0), charge=0.0, type=0)],
                **settings,
            )

        good = [(0.5, 0.25, 0.0, 3.5), (0.0, 0.0, 0.0, 0.0)]
        methane_with_pockets = component(blocking_pockets=good)
        self.assertEqual([tuple(sphere) for sphere in methane_with_pockets.blocking_pockets], good)
        for sphere in (
            (0.5, 0.5, 0.5, -3.0),
            (0.5, 0.5, 0.5, math.nan),
            (0.5, 0.5, 0.5, math.inf),
            (math.inf, 0.5, 0.5, 3.0),
            (0.5, math.nan, 0.5, 3.0),
        ):
            with self.assertRaises(ValueError, msg=str(sphere)):
                component(blocking_pockets=[good[0], sphere])
            with self.assertRaises(ValueError, msg=str(sphere)):
                methane_with_pockets.blocking_pockets = [sphere]
        self.assertEqual([tuple(sphere) for sphere in methane_with_pockets.blocking_pockets], good)
        methane_with_pockets.blocking_pockets = good[:1]
        self.assertEqual(len(methane_with_pockets.blocking_pockets), 1)


class PartialMolarProperties(unittest.TestCase):
    """What has no value is an empty list, as for the enthalpy of adsorption."""

    def averages(self, number_of_molecules: int, move: str, system_move: str | None = None):
        force_field = methane_force_field()
        moves = raspalib.MCMoveProbabilities(**{"translation_probability": 0.5, move: 1.0})
        system = raspalib.System(
            force_field=force_field,
            simulation_box=raspalib.SimulationBox(a=30.0, b=30.0, c=30.0),
            external_temperature=300.0,
            external_pressure=5.0e6,
            components=[methane(force_field, "CH4", moves)],
            initial_number_of_molecules=[number_of_molecules],
            system_probabilities=raspalib.MCMoveProbabilities(**({system_move: 0.1} if system_move else {})),
        )
        mc = raspalib.MonteCarlo(
            number_of_cycles=200, number_of_initialization_cycles=20, systems=[system], random_seed=3
        )
        if number_of_molecules > 0:
            mc.run()
        sampled = mc.systems[0].average_partial_molar_properties
        return sampled, *sampled.average_properties()

    def test_a_fixed_volume_has_no_partial_molar_volume(self):
        sampled, average, error = self.averages(30, "swap_probability")
        self.assertFalse(sampled.variable_volume)
        self.assertTrue(average.defined)
        self.assertEqual((len(average.partial_molar_energy), len(error.partial_molar_energy)), (1, 1))
        self.assertLess(average.partial_molar_energy[0], 0.0)
        self.assertEqual((len(average.partial_molar_volume), len(error.partial_molar_volume)), (0, 0))

    def test_a_volume_that_changes_has_one(self):
        sampled, average, error = self.averages(30, "swap_probability", "volume_change_probability")
        self.assertTrue(sampled.variable_volume)
        self.assertTrue(average.defined)
        self.assertEqual((len(average.partial_molar_volume), len(error.partial_molar_volume)), (1, 1))

    def test_without_samples_there_are_none(self):
        _, average, error = self.averages(0, "swap_probability")
        self.assertFalse(average.defined)
        self.assertFalse(error.defined)
        for data in (average, error):
            self.assertEqual((len(data.partial_molar_energy), len(data.partial_molar_volume)), (0, 0))


class MovesOfTheSystem(unittest.TestCase):
    """The moves of the whole system are given to the system, which decides from them what it samples."""

    keywords = (
        "volume_change_probability",
        "anisotropic_volume_change_probability",
        "gibbs_volume_change_probability",
        "parallel_tempering_probability",
        "hybrid_mc_probability",
        "translation_smart_mc_all_probability",
        "reaction_cbmc_probability",
        "cross_link_swap_probability",
    )

    def test_a_component_does_not_take_them(self):
        force_field = methane_force_field()
        for keyword in self.keywords:
            moves = raspalib.MCMoveProbabilities(**{keyword: 0.5})
            with self.assertRaises(ValueError, msg=keyword):
                methane(force_field, "CH4", moves)
        # (the transfers between two boxes are moves of a component)
        methane(force_field, "CH4", raspalib.MCMoveProbabilities(gibbs_swap_cbmc_probability=0.5))

    def test_one_that_is_set_on_a_component_is_seen_by_the_driver(self):
        force_field = methane_force_field()
        component = methane(force_field, "CH4", raspalib.MCMoveProbabilities(translation_probability=1.0))
        component.mc_moves_probabilities[raspalib.Move.Types.VOLUME_CHANGE] = 0.1
        system = methane_box([component], [10], pressure=1e5)
        with self.assertRaises(ValueError):
            raspalib.MonteCarlo(number_of_cycles=5, number_of_initialization_cycles=5, systems=[system])

    def test_one_that_is_given_to_a_component_without_moves_is_seen_by_the_driver(self):
        # Such a component is left out of the draw. With a move that the system has as well in its table it was drawn
        # as often as the one that moves, and made that move every time.
        force_field = methane_force_field()
        volume = raspalib.Move.Types.VOLUME_CHANGE

        def box(immobile_probability):
            components = [
                methane(force_field, "CH4", raspalib.MCMoveProbabilities(translation_probability=1.0)),
                methane(force_field, "fixed", raspalib.MCMoveProbabilities()),
            ]
            system = methane_box(
                components,
                [10, 2],
                pressure=1e5,
                system_probabilities=raspalib.MCMoveProbabilities(volume_change_probability=0.01),
            )
            self.assertEqual(system.components[1].mc_moves_probabilities[volume], 0.0)
            system.components[1].mc_moves_probabilities[volume] = immobile_probability
            return system

        schedule = {"number_of_cycles": 5, "number_of_initialization_cycles": 5}
        raspalib.MonteCarlo(systems=[box(0.0)], **schedule)
        with self.assertRaises(ValueError):
            raspalib.MonteCarlo(systems=[box(0.01)], **schedule)


class InsertionStatistics(unittest.TestCase):
    def test_they_have_the_blocks_of_the_component(self):
        # the moves write into the block of the run: statistics of fewer blocks were written past their end
        force_field = methane_force_field()
        moves = raspalib.MCMoveProbabilities(translation_probability=1.0, widom_probability=1.0)
        system = methane_box([methane(force_field, "CH4", moves)], [20])
        fewer = raspalib.System(
            force_field=force_field,
            simulation_box=raspalib.SimulationBox(a=30.0, b=30.0, c=30.0),
            external_temperature=300.0,
            components=[methane(force_field, "CH4", moves)],
            initial_number_of_molecules=[20],
            number_of_blocks=3,
        )
        same = methane_box([methane(force_field, "CH4", moves)], [20])
        for name in ("average_rosenbluth_weights", "average_gibbs_rosenbluth_weights"):
            with self.assertRaises(ValueError, msg=name):
                setattr(system.components[0], name, getattr(fewer.components[0], name))
            setattr(system.components[0], name, getattr(same.components[0], name))
        raspalib.MonteCarlo(number_of_cycles=10, systems=[system], random_seed=12).run()
        weight, _ = system.components[0].average_rosenbluth_weights.result()
        self.assertGreater(weight, 0.0)


class ForceFieldSettings(unittest.TestCase):
    def test_a_pseudo_atom_has_a_finite_mass_charge_and_polarizability(self):
        def pseudo_atom(**keywords) -> raspalib.PseudoAtom:
            return raspalib.PseudoAtom(**{**dict(name="A", framework_type=False, mass=16.0, charge=0.0), **keywords})

        for keyword, values in (
            ("mass", (-1.0, math.inf, math.nan)),
            ("charge", (math.inf, -math.inf, math.nan)),
            ("polarizability", (-1.0, math.inf, math.nan)),
        ):
            for value in values:
                with self.assertRaises(ValueError, msg=f"{keyword} = {value}"):
                    pseudo_atom(**{keyword: value})
        # a massless site and a negative charge are what force fields have
        pseudo_atom(mass=0.0, charge=-0.8, polarizability=1.2)

    def test_the_charge_method_changes_the_electrostatics(self):
        energies = {}
        for method in (raspalib.ForceField.ChargeMethod.EWALD, raspalib.ForceField.ChargeMethod.WOLF):
            force_field = co2_force_field()
            force_field.charge_method = method
            component = raspalib.Component(
                force_field=force_field,
                component_name="CO2",
                critical_temperature=304.1282,
                critical_pressure=7377300.0,
                acentric_factor=0.22394,
                defined_atoms=[
                    raspalib.Atom(position=(0.0, 0.0, 1.149), charge=-0.3256, type=1),
                    raspalib.Atom(position=(0.0, 0.0, 0.0), charge=0.6512, type=0),
                    raspalib.Atom(position=(0.0, 0.0, -1.149), charge=-0.3256, type=1),
                ],
                particle_probabilities=raspalib.MCMoveProbabilities(
                    translation_probability=0.5, rotation_probability=0.5
                ),
            )
            system = raspalib.System(
                force_field=force_field,
                simulation_box=raspalib.SimulationBox(a=30.0, b=30.0, c=30.0),
                external_temperature=300.0,
                components=[component],
                initial_number_of_molecules=[40],
            )
            mc = raspalib.MonteCarlo(
                number_of_cycles=40, number_of_initialization_cycles=20, systems=[system], random_seed=12
            )
            mc.run()
            energies[method] = average_energy(system)
        ewald, wolf = energies.values()
        self.assertNotEqual(ewald, 0.0)
        self.assertNotEqual(wolf, 0.0)
        self.assertNotEqual(ewald, wolf)

    def test_the_ewald_settings(self):
        force_field = co2_force_field()
        self.assertEqual(force_field.charge_method, raspalib.ForceField.ChargeMethod.EWALD)
        self.assertTrue(force_field.automatic_ewald)

        force_field.set_ewald_parameters(alpha=0.3, number_of_wave_vectors=(6, 7, 8))
        self.assertEqual(force_field.ewald_alpha, 0.3)
        self.assertEqual(force_field.number_of_wave_vectors, (6, 7, 8))
        self.assertFalse(force_field.automatic_ewald)

        force_field.ewald_precision = 1.0e-8
        self.assertEqual(force_field.ewald_precision, 1.0e-8)
        self.assertTrue(force_field.automatic_ewald)

        force_field.modified_shifted_force_beta = 0.25
        force_field.omit_ewald_fourier = True
        force_field.compute_polarization = True
        force_field.omit_inter_polarization = False
        force_field.omit_inter_interactions = True
        self.assertEqual(force_field.modified_shifted_force_beta, 0.25)
        self.assertTrue(force_field.omit_ewald_fourier)
        self.assertTrue(force_field.compute_polarization)
        self.assertFalse(force_field.omit_inter_polarization)
        self.assertTrue(force_field.omit_inter_interactions)
        self.assertEqual(
            (force_field.cutoff_framework_vdw, force_field.cutoff_molecule_vdw, force_field.cutoff_coulomb),
            (12.0, 12.0, 12.0),
        )

    def test_what_is_refused(self):
        force_field = co2_force_field()
        with self.assertRaises(ValueError):
            force_field.ewald_precision = 0.0
        with self.assertRaises(ValueError):
            force_field.modified_shifted_force_beta = -1.0
        with self.assertRaises(ValueError):
            force_field.set_ewald_parameters(alpha=0.0, number_of_wave_vectors=(6, 6, 6))
        # a value that is not finite is refused as well: an infinity is positive (an infinite cutoff gave the number
        # of cells of a framework as the conversion of an infinity to an integer)
        for name in (
            "ewald_precision",
            "modified_shifted_force_beta",
            "cutoff_framework_vdw",
            "cutoff_molecule_vdw",
            "cutoff_coulomb",
        ):
            before = getattr(force_field, name)
            for value in (float("inf"), float("nan")):
                with self.assertRaises(ValueError, msg=f"{name} = {value}"):
                    setattr(force_field, name, value)
            self.assertEqual(getattr(force_field, name), before)


class MolecularDynamicsEnsembles(unittest.TestCase):
    def run_md(self, system: raspalib.System) -> raspalib.MolecularDynamics:
        md = raspalib.MolecularDynamics(
            number_of_cycles=300,
            number_of_initialization_cycles=100,
            number_of_equilibration_cycles=100,
            systems=[system],
            random_seed=12,
        )
        md.run()
        return md

    def thermostat(self) -> raspalib.Thermostat:
        return raspalib.Thermostat(
            thermostat_chain_length=5, number_of_yoshida_suzuki_steps=5, time_scale_parameter=0.15
        )

    def co2_fluid(self, pressure: float | None) -> raspalib.System:
        force_field = co2_force_field()
        component = co2_system().components[0]
        system = raspalib.System(
            force_field=force_field,
            simulation_box=raspalib.SimulationBox(a=30.0, b=30.0, c=30.0),
            external_temperature=300.0,
            external_pressure=pressure,
            components=[component],
            initial_number_of_molecules=[60],
        )
        system.time_step = 0.0005
        return system

    def test_the_volume_is_constant_with_a_thermostat_only(self):
        system = self.co2_fluid(pressure=None)
        self.assertEqual(system.molecular_dynamics_ensemble, raspalib.MolecularDynamicsEnsemble.NVE)
        system.set_thermostat(self.thermostat())
        # a thermostat makes constant energy into constant temperature
        self.assertEqual(system.molecular_dynamics_ensemble, raspalib.MolecularDynamicsEnsemble.NVT)
        self.assertIsNone(system.thermobarostat)
        self.run_md(system)

        self.assertAlmostEqual(system.simulation_box.volume, 27000.0, places=6)
        temperature, _ = system.average_temperature.result()
        self.assertGreater(temperature, 150.0)
        self.assertLess(temperature, 450.0)
        translational, _ = system.average_translational_temperature.result()
        rotational, _ = system.average_rotational_temperature.result()
        self.assertGreater(translational, 0.0)
        self.assertGreater(rotational, 0.0)

    def test_removing_the_thermostat_gives_constant_energy_again(self):
        system = self.co2_fluid(pressure=None)
        system.set_thermostat(self.thermostat())
        system.set_thermostat(None)
        self.assertEqual(system.molecular_dynamics_ensemble, raspalib.MolecularDynamicsEnsemble.NVE)
        self.assertIsNone(system.thermostat)

    def test_a_barostat_changes_the_volume(self):
        system = self.co2_fluid(pressure=5.0e7)
        system.set_thermostat(self.thermostat())
        system.set_thermobarostat(raspalib.Thermobarostat(ensemble=raspalib.MolecularDynamicsEnsemble.NPT))
        self.assertEqual(system.molecular_dynamics_ensemble, raspalib.MolecularDynamicsEnsemble.NPT)
        self.assertEqual(system.thermobarostat.cell_type, raspalib.CellType.ISOTROPIC)
        self.run_md(system)

        self.assertNotAlmostEqual(system.simulation_box.volume, 27000.0, places=3)
        average_box, _ = system.average_simulation_box.result()
        self.assertNotAlmostEqual(average_box.volume, 27000.0, places=3)

    def test_the_settings_of_a_barostat(self):
        ensembles = raspalib.MolecularDynamicsEnsemble
        barostat = raspalib.Thermobarostat(
            ensemble=ensembles.NPTPR,
            barostat_chain_length=3,
            number_of_yoshida_suzuki_steps=3,
            time_scale_parameter=2.0,
            number_of_respa_steps=2,
            coupling=raspalib.BarostatCoupling.ATOMIC,
        )
        self.assertEqual(barostat.ensemble, ensembles.NPTPR)
        self.assertEqual(barostat.cell_type, raspalib.CellType.REGULAR)
        self.assertEqual(barostat.coupling, raspalib.BarostatCoupling.ATOMIC)
        self.assertEqual(barostat.barostat_chain_length, 3)
        self.assertEqual(barostat.number_of_yoshida_suzuki_steps, 3)
        self.assertEqual(barostat.number_of_respa_steps, 2)
        self.assertEqual(barostat.time_scale_parameter, 2.0)
        self.assertEqual(
            raspalib.Thermobarostat(ensemble=ensembles.NPTPR, cell_type=raspalib.CellType.MONOCLINIC).cell_type,
            raspalib.CellType.MONOCLINIC,
        )

        for ensemble in (ensembles.NVE, ensembles.NVT, ensembles.MUVT):
            with self.assertRaises(ValueError):
                raspalib.Thermobarostat(ensemble=ensemble)
        with self.assertRaises(ValueError):
            raspalib.Thermobarostat(ensemble=ensembles.NPT, barostat_chain_length=0)
        with self.assertRaises(ValueError):
            raspalib.Thermobarostat(ensemble=ensembles.NPT, time_scale_parameter=0.0)

        system = self.co2_fluid(pressure=1.0e5)
        system.set_thermobarostat(barostat)
        self.assertEqual(system.thermobarostat.barostat_chain_length, 3)
        self.assertEqual(system.thermobarostat.coupling, raspalib.BarostatCoupling.ATOMIC)
        system.set_thermobarostat(None)
        self.assertIsNone(system.thermobarostat)

    def test_a_barostat_takes_the_factorizations_that_exist(self):
        # The Yoshida-Suzuki factorizations of 1, 3, 5, 7 and 9 steps, as a thermostat has them. Any other number
        # was taken, and failed only where a system builds its barostat from the settings.
        npt = raspalib.MolecularDynamicsEnsemble.NPT
        for steps in (1, 3, 5, 7, 9):
            barostat = raspalib.Thermobarostat(ensemble=npt, number_of_yoshida_suzuki_steps=steps)
            self.assertEqual(barostat.number_of_yoshida_suzuki_steps, steps)
        for steps in (0, 2, 4, 6, 8, 10, 11):
            with self.assertRaises(ValueError, msg=str(steps)):
                raspalib.Thermobarostat(ensemble=npt, number_of_yoshida_suzuki_steps=steps)

    def test_a_thermostat_has_a_finite_positive_time_scale(self):
        for value in (math.inf, -math.inf, math.nan, 0.0, -0.15):
            with self.assertRaises((ValueError, RuntimeError), msg=str(value)):
                raspalib.Thermostat(time_scale_parameter=value)
        for value in (math.inf, math.nan):
            with self.assertRaises(ValueError, msg=str(value)):
                raspalib.Thermobarostat(ensemble=raspalib.MolecularDynamicsEnsemble.NPT, time_scale_parameter=value)
        raspalib.Thermostat(time_scale_parameter=1.0e6)


class SystemSettings(unittest.TestCase):
    def test_the_settings_of_a_system(self):
        system = co2_system()
        self.assertEqual(system.temperature, 300.0)

        system.external_pressure_diagonal = (1.0e5, 2.0e5, 3.0e5)
        self.assertEqual(system.external_pressure_diagonal, (1.0e5, 2.0e5, 3.0e5))

        system.molecular_dynamics_ensemble = raspalib.MolecularDynamicsEnsemble.MUVT
        self.assertEqual(system.molecular_dynamics_ensemble, raspalib.MolecularDynamicsEnsemble.MUVT)

        system.number_of_hybrid_mc_steps = 4
        self.assertEqual(system.number_of_hybrid_mc_steps, 4)
        with self.assertRaises(ValueError):
            system.number_of_hybrid_mc_steps = 0

    def test_a_helium_void_fraction_that_is_not_finite_is_refused(self):
        force_field = methane_force_field()
        moves = raspalib.MCMoveProbabilities(translation_probability=1.0)
        for value in (math.inf, math.nan):
            with self.assertRaises(ValueError, msg=str(value)):
                raspalib.System(
                    force_field=force_field,
                    simulation_box=raspalib.SimulationBox(a=30.0, b=30.0, c=30.0),
                    external_temperature=300.0,
                    helium_void_fraction=value,
                    components=[methane(force_field, "CH4", moves)],
                    initial_number_of_molecules=[10],
                )


class FugacityCoefficients(unittest.TestCase):
    def test_a_coefficient_given_to_a_component_is_kept(self):
        # a coefficient handed to the constructor is one that was given: the equation of state leaves it, and so
        # does a pressure set afterwards (both replaced it by the Peng-Robinson value)
        moves = raspalib.MCMoveProbabilities(translation_probability=0.5, swap_probability=0.5)
        force_field = methane_force_field()
        given = methane(force_field, "CH4", moves)
        self.assertEqual(given.fugacity_coefficient, 1.0)
        eos = raspalib.EquationOfState
        eos(
            eos.EquationOfStateType.PENG_ROBINSON,
            eos.MixingRules.VAN_DER_WAALS,
            200.0,
            3.0e6,
            raspalib.SimulationBox(a=30.0, b=30.0, c=30.0),
            1.0,
            [given],
        )
        self.assertEqual(given.fugacity_coefficient, 1.0)

        system = methane_box([methane(force_field, "CH4", moves)], [0], pressure=1.0e5)
        system.external_pressure_diagonal = (3.0e6, 3.0e6, 3.0e6)
        self.assertEqual(system.components[0].fugacity_coefficient, 1.0)

        # one that is left to the equation of state is computed, and computed again for the new pressure
        system.components[0].fugacity_coefficient = None
        system.external_pressure_diagonal = (3.0e6, 3.0e6, 3.0e6)
        at_high_pressure = system.components[0].fugacity_coefficient
        self.assertIsNotNone(at_high_pressure)
        self.assertLess(at_high_pressure, 1.0)
        system.external_pressure_diagonal = (1.0e5, 1.0e5, 1.0e5)
        self.assertGreater(system.components[0].fugacity_coefficient, at_high_pressure)

    def test_what_is_refused(self):
        moves = raspalib.MCMoveProbabilities(translation_probability=0.5, swap_probability=0.5)
        force_field = methane_force_field()
        component = methane(force_field, "CH4", moves)
        for value in (-1.0, 0.0, math.inf, math.nan):
            with self.assertRaises(ValueError, msg=str(value)):
                component.fugacity_coefficient = value

        # a negative hydrostatic pressure has no reservoir to exchange molecules with
        system = methane_box([methane(force_field, "CH4", moves)], [0], pressure=1.0e5)
        with self.assertRaises(ValueError):
            system.external_pressure_diagonal = (-1.0e5, -1.0e5, -1.0e5)
        self.assertEqual(system.external_pressure_diagonal, (1.0e5, 1.0e5, 1.0e5))
        # without such a component it is the tension of the box, and is taken
        closed = methane_box(
            [methane(force_field, "CH4", raspalib.MCMoveProbabilities(translation_probability=1.0))], [10]
        )
        closed.external_pressure_diagonal = (-1.0e5, -1.0e5, -1.0e5)
        self.assertEqual(closed.external_pressure_diagonal, (-1.0e5, -1.0e5, -1.0e5))

    def fluid_component(
        self, name: str, critical_temperature: float, critical_pressure: float, acentric_factor: float
    ) -> raspalib.Component:
        # a component that is exchanged with the reservoir, its coefficient left to the equation of state
        return raspalib.Component(
            force_field=methane_force_field(),
            component_name=name,
            critical_temperature=critical_temperature,
            critical_pressure=critical_pressure,
            acentric_factor=acentric_factor,
            defined_atoms=[raspalib.Atom(position=(0.0, 0.0, 0.0), charge=0.0, type=0)],
            particle_probabilities=raspalib.MCMoveProbabilities(translation_probability=0.5, swap_probability=0.5),
        )

    def test_a_coefficient_set_to_none_on_a_system_is_computed_for_the_run(self):
        # The components of a system are live objects, and the equation of state is computed when the system is
        # constructed: a coefficient set to None afterwards stayed None through the run, which the swap moves take
        # for one, an ideal gas. The driver computes it for the system it takes.
        system = methane_box([self.fluid_component("CH4", 190.564, 4599200.0, 0.01142)], [0], pressure=5.0e6)
        computed = system.components[0].fugacity_coefficient
        self.assertLess(computed, 0.95)

        # one that is given is kept by the driver
        system.components[0].fugacity_coefficient = 1.0
        raspalib.MonteCarlo(number_of_cycles=2, systems=[system], random_seed=12).run()
        self.assertEqual(system.components[0].fugacity_coefficient, 1.0)

        system.components[0].fugacity_coefficient = None
        mc = raspalib.MonteCarlo(number_of_cycles=2, systems=[system], random_seed=12)
        self.assertEqual(mc.systems[0].components[0].fugacity_coefficient, computed)
        mc.run()
        self.assertEqual(system.components[0].fugacity_coefficient, computed)

    def test_a_mole_fraction_set_on_a_system_is_normalized_and_the_fluid_follows_it(self):
        # A mole fraction set on a component of a system was used as it is: not normalized, next to the fugacity
        # coefficients of the composition the system was constructed with.
        methane_constants = (190.564, 4599200.0, 0.01142)
        carbon_dioxide_constants = (304.1282, 7377300.0, 0.22394)
        system = methane_box(
            [self.fluid_component("A", *methane_constants), self.fluid_component("B", *carbon_dioxide_constants)],
            [0, 0],
            pressure=5.0e6,
        )
        self.assertEqual([component.mol_fraction for component in system.components], [0.5, 0.5])
        equimolar = [component.fugacity_coefficient for component in system.components]

        system.components[0].mol_fraction = 10.0
        raspalib.MonteCarlo(number_of_cycles=2, systems=[system], random_seed=12).run()

        # (to rounding: the build may multiply by the reciprocal of the sum)
        fractions = [component.mol_fraction for component in system.components]
        self.assertAlmostEqual(fractions[0], 10.0 / 10.5, places=12)
        self.assertAlmostEqual(fractions[1], 0.5 / 10.5, places=12)

        # the coefficients are those of the mixture as it is now (the two routines evaluate the same expressions,
        # and agree to rounding), not those of the equimolar one
        eos = raspalib.EquationOfState
        expected = eos.compute_fluid_properties(
            300.0,
            5.0e6,
            [
                eos.FluidInput(*methane_constants, fractions[0]),
                eos.FluidInput(*carbon_dioxide_constants, fractions[1]),
            ],
        )
        for component, result, before in zip(system.components, expected, equimolar):
            self.assertAlmostEqual(component.fugacity_coefficient, result.fugacity_coefficient, places=10)
            self.assertNotAlmostEqual(component.fugacity_coefficient, before, places=3)

        # a coefficient that is given is kept with the new composition too, and the others are computed
        system.components[1].fugacity_coefficient = 0.75
        system.components[0].mol_fraction = 0.25
        self.assertIsNone(system.components[0].fugacity_coefficient)
        self.assertEqual(system.components[1].fugacity_coefficient, 0.75)
        raspalib.MonteCarlo(number_of_cycles=2, systems=[system], random_seed=12).run()
        self.assertEqual(system.components[1].fugacity_coefficient, 0.75)
        self.assertIsNotNone(system.components[0].fugacity_coefficient)

    def test_a_mole_fraction_set_on_the_systems_of_a_driver_is_taken_up(self):
        # the systems of the driver itself are live objects too: before a phase, and in a call-back during one
        mixture = [("A", 190.564, 4599200.0, 0.01142), ("B", 304.1282, 7377300.0, 0.22394)]

        def fluid_of(fractions: tuple[float, float]) -> list[tuple[float, float]]:
            components = [self.fluid_component(*constants) for constants in mixture]
            for component, fraction in zip(components, fractions):
                component.mol_fraction = fraction
            system = methane_box(components, [0, 0], pressure=5.0e6)
            return [(component.mol_fraction, component.fugacity_coefficient) for component in system.components]

        def assert_fluid(system: raspalib.System, fractions: tuple[float, float]) -> None:
            for component, (fraction, coefficient) in zip(system.components, fluid_of(fractions)):
                self.assertAlmostEqual(component.mol_fraction, fraction, places=12)
                self.assertAlmostEqual(component.fugacity_coefficient, coefficient, places=10)

        system = methane_box([self.fluid_component(*constants) for constants in mixture], [0, 0], pressure=5.0e6)
        mc = raspalib.MonteCarlo(number_of_cycles=20, systems=[system], random_seed=12)
        mc.systems[0].components[0].mol_fraction = 1.5
        mc.setup()
        assert_fluid(mc.systems[0], (0.75, 0.25))

        mc.systems[0].components[1].fugacity_coefficient = None
        seen = []

        def call_back() -> None:
            components = mc.systems[0].components
            seen.append([component.fugacity_coefficient for component in components])
            if len(seen) == 1:
                components[0].mol_fraction = 0.25 / 3.0

        mc.production(call_back_function=call_back, call_back_every=5)
        self.assertEqual(len(seen), 4)
        for coefficients, fractions in zip(seen, ((0.75, 0.25), (0.25, 0.75), (0.25, 0.75), (0.25, 0.75))):
            for coefficient, (_, expected) in zip(coefficients, fluid_of(fractions)):
                self.assertAlmostEqual(coefficient, expected, places=10)
        assert_fluid(system, (0.25, 0.75))

    def test_the_pressure_of_a_mixture_takes_normalized_mole_fractions(self):
        # the equation of state of a new pressure was made with the mole fractions as they had been set
        def coefficients(fractions: tuple[float, float], pressure: float | None) -> list[float]:
            mixture = [("A", 190.564, 4599200.0, 0.01142), ("B", 304.1282, 7377300.0, 0.22394)]
            system = methane_box([self.fluid_component(*constants) for constants in mixture], [0, 0], pressure=5.0e6)
            for component, fraction in zip(system.components, fractions):
                component.mol_fraction = fraction
            if pressure is not None:
                system.external_pressure_diagonal = (pressure, pressure, pressure)
            self.assertAlmostEqual(sum(component.mol_fraction for component in system.components), 1.0, places=12)
            return [component.fugacity_coefficient for component in system.components]

        for given, normalized in zip(coefficients((3.0, 1.0), 6.0e6), coefficients((0.75, 0.25), 6.0e6)):
            self.assertAlmostEqual(given, normalized, places=10)

    def test_the_excess_molecules_follow_a_mole_fraction_when_every_coefficient_is_given(self):
        # The molecules of the bulk fluid that are subtracted for the excess loading were those of the old
        # composition, also where no coefficient had to be computed.
        def excess_molecules(system: raspalib.System) -> list[float]:
            descriptions = [
                component.print_status(index, methane_force_field(), 5.0e6)
                for index, component in enumerate(system.components)
            ]
            return [float(re.search(r"Excess molecules:\s+(\S+)", text).group(1)) for text in descriptions]

        def system_of(fractions: tuple[float, float]) -> raspalib.System:
            components = [
                self.fluid_component("A", 190.564, 4599200.0, 0.01142),
                self.fluid_component("B", 304.1282, 7377300.0, 0.22394),
            ]
            for component, fraction in zip(components, fractions):
                component.mol_fraction = fraction
                component.fugacity_coefficient = 0.8
            return methane_box(components, [0, 0], pressure=5.0e6)

        expected = excess_molecules(system_of((0.9, 0.1)))
        self.assertAlmostEqual(expected[0] / expected[1], 9.0, places=8)

        changed = system_of((0.5, 0.5))
        for component, fraction in zip(changed.components, (0.9, 0.1)):
            component.mol_fraction = fraction
        raspalib.MonteCarlo(number_of_cycles=2, systems=[changed], random_seed=12).run()
        self.assertEqual([component.fugacity_coefficient for component in changed.components], [0.8, 0.8])
        for value, reference in zip(excess_molecules(changed), expected):
            self.assertAlmostEqual(value, reference, places=8)

    def test_the_excess_loading_follows_the_volume_when_the_fluid_is_computed_again(self):
        # The excess molecules are those of a box of the fluid, and scale with the volume from that box. Computed
        # again after a run had changed the volume, they were scaled from the box the system was made with.
        def excess_loading(system: raspalib.System) -> float:
            text = system.average_loadings.write_averages_statistics(system.components, 1000.0, None)
            return float(re.search(r"Excess loading average\s+(\S+) .*\[molecules/cell\]", text).group(1))

        moves = raspalib.MCMoveProbabilities(translation_probability=0.5, swap_probability=0.5)
        system = raspalib.System(
            force_field=methane_force_field(),
            simulation_box=raspalib.SimulationBox(a=30.0, b=30.0, c=30.0),
            has_external_field=False,
            external_temperature=300.0,
            external_pressure=5.0e6,
            helium_void_fraction=1.0,
            framework_components=None,
            components=[methane(methane_force_field(), "CH4", moves)],
            initial_number_of_molecules=[30],
            number_of_blocks=5,
            system_probabilities=raspalib.MCMoveProbabilities(volume_change_probability=0.5),
        )
        raspalib.MonteCarlo(number_of_cycles=100, systems=[system], random_seed=12).run()
        volume = system.simulation_box.volume
        self.assertGreater(abs(volume / 27000.0 - 1.0), 0.01)
        expected = excess_loading(system)

        # (the pressure it had, so the same fluid in the box as it is now)
        system.external_pressure_diagonal = (5.0e6, 5.0e6, 5.0e6)
        self.assertAlmostEqual(excess_loading(system), expected, delta=1.0e-5 * abs(expected))

        eos = raspalib.EquationOfState
        for edge in (30.0, 45.0):
            eos(
                eos.EquationOfStateType.PENG_ROBINSON,
                eos.MixingRules.VAN_DER_WAALS,
                300.0,
                5.0e6,
                raspalib.SimulationBox(a=edge, b=edge, c=edge),
                1.0,
                system.components,
            )
            self.assertAlmostEqual(excess_loading(system), expected, delta=1.0e-5 * abs(expected))

    def test_a_coefficient_of_another_equation_of_state_is_kept_for_the_run(self):
        # 'EquationOfState' computes the coefficients of the components of a system with the equation asked for: a
        # driver takes them as they are, as long as nothing they were computed from is changed on the components
        system = methane_box([self.fluid_component("CH4", 190.564, 4599200.0, 0.01142)], [0], pressure=5.0e6)
        peng_robinson = system.components[0].fugacity_coefficient
        eos = raspalib.EquationOfState
        eos(
            eos.EquationOfStateType.SOAVE_REDLICH_KWONG,
            eos.MixingRules.VAN_DER_WAALS,
            300.0,
            5.0e6,
            system.simulation_box,
            1.0,
            system.components,
        )
        soave = system.components[0].fugacity_coefficient
        self.assertNotAlmostEqual(soave, peng_robinson, places=3)
        for _ in range(2):
            raspalib.MonteCarlo(number_of_cycles=2, systems=[system], random_seed=12).run()
            self.assertEqual(system.components[0].fugacity_coefficient, soave)

        # the mole fraction it has already changes nothing
        system.components[0].mol_fraction = 1.0
        self.assertEqual(system.components[0].fugacity_coefficient, soave)
        # without a coefficient it is that of the system, the Peng-Robinson equation
        system.components[0].fugacity_coefficient = None
        raspalib.MonteCarlo(number_of_cycles=2, systems=[system], random_seed=12).run()
        self.assertEqual(system.components[0].fugacity_coefficient, peng_robinson)


class SimulationBoxCells(unittest.TestCase):
    """A box made from a cell is checked as one made from lengths and angles is."""

    def test_a_cell_without_a_positive_volume_is_refused(self):
        triclinic = raspalib.SimulationBox.SimulationBoxType.TRICLINIC
        rectangular = raspalib.SimulationBox.SimulationBoxType.RECTANGULAR
        cell = ((30.0, 0.0, 0.0), (0.0, 30.0, 0.0), (0.0, 0.0, 30.0))
        box = raspalib.SimulationBox(cell=cell, type=rectangular)
        self.assertAlmostEqual(box.volume, 27000.0)

        # a diagonal with a negative length is not the diagonal of a rectangular box, whose images are taken by
        # the lengths: diag(30, -30, -30) has a positive volume, and is a triclinic cell
        turned = ((30.0, 0.0, 0.0), (0.0, -30.0, 0.0), (0.0, 0.0, -30.0))
        with self.assertRaises(ValueError):
            raspalib.SimulationBox(cell=turned, type=rectangular)
        self.assertAlmostEqual(raspalib.SimulationBox(cell=turned, type=triclinic).volume, 27000.0)

        # left-handed, flat and not finite: no box
        for bad in (
            ((30.0, 0.0, 0.0), (0.0, 30.0, 0.0), (0.0, 0.0, -30.0)),
            ((30.0, 0.0, 0.0), (0.0, 30.0, 0.0), (30.0, 30.0, 0.0)),
            ((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 0.0)),
            ((math.nan, 0.0, 0.0), (0.0, 30.0, 0.0), (0.0, 0.0, 30.0)),
            ((math.inf, 0.0, 0.0), (0.0, 30.0, 0.0), (0.0, 0.0, 30.0)),
        ):
            with self.subTest(cell=bad):
                with self.assertRaises(ValueError):
                    raspalib.SimulationBox(cell=bad, type=triclinic)


class Restart(unittest.TestCase):
    def driver(self, number_of_cycles: int) -> raspalib.MonteCarlo:
        return raspalib.MonteCarlo(
            number_of_cycles=number_of_cycles,
            number_of_initialization_cycles=20,
            write_binary_restart_every=10,
            systems=[co2_system()],
            random_seed=12,
            output_to_files=True,
        )

    def test_a_run_continues_from_a_binary_restart_file(self):
        previous_directory = os.getcwd()
        with tempfile.TemporaryDirectory() as directory:
            os.chdir(directory)
            try:
                # restart files are written every 10 cycles: the last one is 5 cycles before the end of the run
                first = self.driver(number_of_cycles=45)
                first.run()
                self.assertTrue(os.path.exists("restart_data.bin"))

                second = self.driver(number_of_cycles=45)
                second.restart_from_binary_file("restart_data.bin")
                restored = second.systems[0].components[0]
                self.assertGreater(translation_counts(restored), 0)
                self.assertLess(translation_counts(restored), translation_counts(first.systems[0].components[0]))

                # the remaining cycles are the same ones: the random-number generator is part of the state
                second.run()
                self.assertNotEqual(average_energy(second.systems[0]), 0.0)
                self.assertEqual(average_energy(second.systems[0]), average_energy(first.systems[0]))
                self.assertEqual(
                    translation_counts(second.systems[0].components[0]),
                    translation_counts(first.systems[0].components[0]),
                )

                with self.assertRaises(Exception):
                    self.driver(number_of_cycles=40).restart_from_binary_file("no_such_file.bin")

                # a file of another number of systems would free the systems a reference still points at: it is
                # refused, and the driver and the reference are left as they were
                two = raspalib.MonteCarlo(
                    number_of_cycles=45,
                    systems=[co2_system(), co2_system()],
                    random_seed=12,
                )
                held = two.systems[1]
                held_component = held.components[0]
                with self.assertRaises(ValueError):
                    two.restart_from_binary_file("restart_data.bin")
                self.assertEqual(len(two.systems), 2)
                self.assertEqual(translation_counts(held_component), 0)
                self.assertEqual(len(held.components), 1)
            finally:
                os.chdir(previous_directory)


class FluidStates(unittest.TestCase):
    def test_the_gas_state_is_bound(self):
        self.assertEqual(int(raspalib.EquationOfState.FluidState.GAS), 5)

    def test_argon_uses_the_stable_root_unless_vapor_is_requested(self):
        eos = raspalib.EquationOfState
        argon = [eos.FluidInput(150.86, 4898000.0, -0.002)]
        stable = eos.compute_fluid_properties(87.0, 101325.0, argon)[0]
        vapor = eos.compute_fluid_properties(87.0, 101325.0, argon, vapor_root=True)[0]
        self.assertEqual(stable.fluid_state, eos.FluidState.LIQUID)
        self.assertEqual(vapor.fluid_state, eos.FluidState.VAPOR)
        self.assertLess(stable.fugacity_coefficient, vapor.fugacity_coefficient)

    def test_a_state_that_is_no_fluid_is_refused(self):
        # A negative pressure or mole fraction passed for an ideal gas (a coefficient and a compressibility of one),
        # a temperature that is not positive divided by zero, and a value that is not a number went through.
        eos = raspalib.EquationOfState

        def methane_input(**keywords):
            return [eos.FluidInput(190.564, 4599200.0, 0.01142, **keywords)]

        for pressure in (-1.0e5, math.inf, math.nan):
            with self.assertRaises(ValueError, msg=f"pressure {pressure}"):
                eos.compute_fluid_properties(300.0, pressure, methane_input())
        for temperature in (0.0, -300.0, math.inf, math.nan):
            with self.assertRaises(ValueError, msg=f"temperature {temperature}"):
                eos.compute_fluid_properties(temperature, 1.0e5, methane_input())

        for arguments in (
            (math.nan, 4599200.0, 0.01142),
            (190.564, math.inf, 0.01142),
            (190.564, 4599200.0, math.nan),
            (190.564, 4599200.0, 0.01142, -0.5),
            (190.564, 4599200.0, 0.01142, math.inf),
        ):
            with self.assertRaises(ValueError, msg=str(arguments)):
                eos.FluidInput(*arguments)
        # a field that is set afterwards is checked where it is used
        changed = methane_input()
        changed[0].mol_fraction = -0.5
        with self.assertRaises(ValueError):
            eos.compute_fluid_properties(300.0, 1.0e5, changed)

        # no pressure is an ideal gas, and a component without critical constants one at any pressure
        without_pressure = eos.compute_fluid_properties(300.0, 0.0, methane_input())[0]
        self.assertEqual(without_pressure.fugacity_coefficient, 1.0)
        ideal = eos.compute_fluid_properties(300.0, 1.0e5, [eos.FluidInput(0.0, 0.0, 0.0)])[0]
        self.assertEqual(ideal.fugacity_coefficient, 1.0)

    def test_a_state_beyond_the_range_of_the_numbers_is_refused(self):
        # (a finite pressure at which the cubic equation has coefficients that are not: there was no root to read
        # the results from, and they were read past the end of an empty list)
        eos = raspalib.EquationOfState
        for form in (
            eos.EquationOfStateType.PENG_ROBINSON,
            eos.EquationOfStateType.PENG_ROBINSON_GASEM,
            eos.EquationOfStateType.SOAVE_REDLICH_KWONG,
        ):
            with self.assertRaises(ValueError, msg=form.name):
                eos.compute_fluid_properties(300.0, 1.0e200, [eos.FluidInput(190.564, 4599200.0, 0.01142)], type=form)

    def test_an_equation_of_state_of_no_fluid_leaves_the_components_as_they_were(self):
        # the results are written to the components that are given: nothing is, when what was given is refused
        eos = raspalib.EquationOfState
        moves = raspalib.MCMoveProbabilities(translation_probability=0.5, swap_probability=0.5)
        component = methane(methane_force_field(), "CH4", moves)
        component.fugacity_coefficient = None
        box = raspalib.SimulationBox(a=30.0, b=30.0, c=30.0)
        peng_robinson = (eos.EquationOfStateType.PENG_ROBINSON, eos.MixingRules.VAN_DER_WAALS)

        eos(*peng_robinson, 300.0, 5.0e6, box, 1.0, [component])
        computed = component.fugacity_coefficient
        self.assertLess(computed, 0.95)

        for temperature, pressure, helium_void_fraction in (
            (300.0, -1.0e5, 1.0),
            (300.0, math.nan, 1.0),
            (0.0, 1.0e5, 1.0),
            (-300.0, 1.0e5, 1.0),
            (math.inf, 1.0e5, 1.0),
            (300.0, 1.0e5, math.nan),
            (300.0, 1.0e5, math.inf),
        ):
            with self.assertRaises(ValueError, msg=f"{temperature} K, {pressure} Pa, {helium_void_fraction}"):
                eos(*peng_robinson, temperature, pressure, box, helium_void_fraction, [component])
            self.assertEqual(component.fugacity_coefficient, computed)


class TypeStubs(unittest.TestCase):
    def test_the_stub_of_the_package_lists_every_name_the_package_exports(self):
        # a type checker takes a name that the stub leaves out of '__all__' for one that is not exported
        stub = pathlib.Path(raspalib.__file__).with_name("__init__.pyi")
        if not stub.exists():
            self.skipTest("the package is installed without its stubs")
        listed = None
        for statement in ast.parse(stub.read_text()).body:
            if isinstance(statement, ast.Assign) and any(
                isinstance(target, ast.Name) and target.id == "__all__" for target in statement.targets
            ):
                listed = [element.value for element in statement.value.elts]
        self.assertIsNotNone(listed)
        self.assertEqual(sorted(set(raspalib.__all__) - set(listed)), [])
        self.assertEqual(sorted(set(listed) - set(raspalib.__all__)), [])


class TimeCorrelationMoves(unittest.TestCase):
    """The MSD follows the molecules by their index; a system made in code is checked by the driver."""

    def test_monte_carlo_refuses_the_msd_with_a_reinsertion(self):
        # (the reinsertion places a molecule at a random position: the trajectory of the MSD jumps)
        system = co2_system()
        system.set_property_msd(raspalib.PropertyMeanSquaredDisplacement(sample_every=1))
        mc = raspalib.MonteCarlo(number_of_cycles=2, systems=[system], random_seed=12)
        with self.assertRaises(RuntimeError):
            mc.setup()

    def test_molecular_dynamics_refuses_the_msd_with_a_swap(self):
        probabilities = raspalib.MCMoveProbabilities(translation_probability=0.5, swap_probability=0.5)
        system = co2_system(move_probabilities=probabilities)
        system.set_property_msd(raspalib.PropertyMeanSquaredDisplacement(sample_every=1))
        md = raspalib.MolecularDynamics(number_of_cycles=2, systems=[system], random_seed=12)
        with self.assertRaises(RuntimeError):
            md.setup()


class Threads(unittest.TestCase):
    def test_the_number_of_threads(self):
        self.assertGreaterEqual(raspalib.number_of_threads(), 1)
        with self.assertRaises(ValueError):
            raspalib.set_number_of_threads(0)
        raspalib.set_number_of_threads(1)
        self.assertEqual(raspalib.number_of_threads(), 1)


if __name__ == "__main__":
    unittest.main()
