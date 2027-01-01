"""What an assignment through the interface keeps of the object it is made to.

A lambda histogram that is given to a component brings its bias, its visits and its statistics; how the component
is wired into its system (whether dU/dlambda is sampled, the bin of the fractional molecule) stays that of the
component. A pair of pseudo-atoms that is given to a force field with a zero epsilon or sigma is a pair without an
interaction, whatever its form, as in the 'BinaryInteractions' of a force-field file. An Ewald alpha of zero is
the undamped form of the charge methods with a cut-off.

    python -m unittest discover -s tests/python -p "*_test.py"
"""

import math
import os
import subprocess
import sys
import unittest

os.environ.setdefault("RASPALIB_QUIET", "1")

import raspalib

from driver_systems_test import co2_force_field
from number_of_blocks_test import co2_component, co2_system
from potentials_test import pair_energy, pseudo_atoms

NUMBER_OF_BLOCKS = 5
NUMBER_OF_LAMBDA_BINS = 21


def sampled_dudlambda(component: raspalib.Component) -> list[float]:
    average, _ = component.lambda_histogram.average_dudlambda()
    return [value for value in average if math.isfinite(value) and value != 0.0]


def run_with_a_fractional_molecule(component: raspalib.Component) -> raspalib.Component:
    system = co2_system(components=[component])
    mc = raspalib.MonteCarlo(
        number_of_cycles=300,
        number_of_initialization_cycles=50,
        number_of_equilibration_cycles=100,
        systems=[system],
        random_seed=12,
    )
    mc.run()
    return system.components[0]


class AHistogramGivenToAComponent(unittest.TestCase):
    def component(self) -> raspalib.Component:
        probabilities = raspalib.MCMoveProbabilities(
            translation_probability=0.5, rotation_probability=0.5, swap_cfcmc_probability=1.0
        )
        return co2_component(probabilities, thermodynamic_integration=True)

    def test_the_component_samples_dudlambda_as_it_was_asked_to(self):
        # (what the next test is held against: the run samples dU/dlambda in some of its bins)
        self.assertTrue(sampled_dudlambda(run_with_a_fractional_molecule(self.component())))

    def test_a_given_histogram_brings_its_bias_and_keeps_the_thermodynamic_integration(self):
        # The whole histogram was assigned, with the settings of the one made here: no dU/dlambda. The component
        # that was made with 'thermodynamic_integration' then ran without it.
        component = self.component()
        given = raspalib.PropertyLambdaProbabilityHistogram(
            number_of_blocks=NUMBER_OF_BLOCKS, number_of_sample_points=NUMBER_OF_LAMBDA_BINS
        )
        bias = [0.05 * bin_ for bin_ in range(NUMBER_OF_LAMBDA_BINS)]
        given.bias_factor = bias
        component.lambda_histogram = given
        self.assertEqual(list(component.lambda_histogram.bias_factor), bias)

        self.assertTrue(sampled_dudlambda(run_with_a_fractional_molecule(component)))

    def test_a_histogram_given_in_the_middle_of_a_run_keeps_the_fractional_molecule_where_it_is(self):
        # The component of a system that has run has its fractional molecule at some bin, and the system has
        # derived the lambda of each bin for it. A histogram given then brings its bias and nothing of that: the
        # run goes on from the bin the molecule is at, and samples dU/dlambda as before.
        system = co2_system(components=[self.component()])
        first = raspalib.MonteCarlo(
            number_of_cycles=200,
            number_of_initialization_cycles=50,
            number_of_equilibration_cycles=50,
            systems=[system],
            random_seed=12,
        )
        first.run()
        self.assertTrue(sampled_dudlambda(system.components[0]))

        given = raspalib.PropertyLambdaProbabilityHistogram(
            number_of_blocks=NUMBER_OF_BLOCKS, number_of_sample_points=NUMBER_OF_LAMBDA_BINS
        )
        bias = [0.02 * bin_ for bin_ in range(NUMBER_OF_LAMBDA_BINS)]
        given.bias_factor = bias
        system.components[0].lambda_histogram = given
        self.assertEqual(list(system.components[0].lambda_histogram.bias_factor), bias)
        # (the statistics are those of the histogram that was given: none yet)
        self.assertFalse(sampled_dudlambda(system.components[0]))

        second = raspalib.MonteCarlo(
            number_of_cycles=200,
            number_of_initialization_cycles=0,
            number_of_equilibration_cycles=0,
            systems=[system],
            random_seed=13,
        )
        second.run()
        self.assertTrue(sampled_dudlambda(system.components[0]))

    def test_a_histogram_of_another_size_is_refused(self):
        component = self.component()
        with self.assertRaises(ValueError):
            component.lambda_histogram = raspalib.PropertyLambdaProbabilityHistogram(
                number_of_blocks=NUMBER_OF_BLOCKS, number_of_sample_points=NUMBER_OF_LAMBDA_BINS + 1
            )

    def test_a_bias_or_a_count_of_visits_that_is_not_finite_is_refused(self):
        # the bias goes into the acceptance of every move in lambda, and the visits make the bias: one value that
        # is not a number spoiled both, and was taken
        histogram = raspalib.PropertyLambdaProbabilityHistogram(
            number_of_blocks=NUMBER_OF_BLOCKS, number_of_sample_points=NUMBER_OF_LAMBDA_BINS
        )
        bias = [0.05 * bin_ for bin_ in range(NUMBER_OF_LAMBDA_BINS)]
        visits = [float(bin_) for bin_ in range(NUMBER_OF_LAMBDA_BINS)]
        histogram.bias_factor = bias
        histogram.histogram = visits
        for value in (math.inf, -math.inf, math.nan):
            with self.assertRaises(ValueError, msg=f"bias {value}"):
                histogram.bias_factor = bias[:-1] + [value]
            with self.assertRaises(ValueError, msg=f"visits {value}"):
                histogram.histogram = visits[:-1] + [value]
        with self.assertRaises(ValueError):
            histogram.histogram = visits[:-1] + [-1.0]
        self.assertEqual(list(histogram.bias_factor), bias)
        self.assertEqual(list(histogram.histogram), visits)
        # a bias may have either sign
        histogram.bias_factor = [-value for value in bias]
        self.assertEqual(list(histogram.bias_factor), [-value for value in bias])


class APairWithoutASizeOrAStrength(unittest.TestCase):
    def force_field(self, pair: raspalib.VDWParameters, **keywords) -> raspalib.ForceField:
        return raspalib.ForceField(
            pseudo_atoms=pseudo_atoms("A", "B"),
            parameters=[raspalib.VDWParameters(100.0, 3.0), raspalib.VDWParameters(400.0, 4.0)],
            shifted=False,
            tail_corrections=False,
            use_charge=False,
            **keywords,
            **{"binary_interactions": [("A", "B", pair)]} if "binary_interactions_14" not in keywords else {},
        )

    def test_a_given_pair_of_a_zero_epsilon_or_sigma_has_no_interaction_in_every_form_with_the_two(self):
        # Only the Lennard-Jones forms were taken: a pair of another form kept its type and its sigma of zero,
        # which its kernel divides by.
        types = raspalib.VDWParameters.Type
        for form in (types.LENNARD_JONES, types.MM3, types.FEYNMAN_HIBBS, types.WEEKS_CHANDLER_ANDERSEN,
                     types.CFF_EPSILON_SIGMA):
            for epsilon, sigma in ((0.0, 0.0), (0.0, 3.2), (50.0, 0.0)):
                # (the Feynman-Hibbs form has the reduced mass as its third parameter)
                parameters = [epsilon, sigma] + ([8.0] if form == types.FEYNMAN_HIBBS else [])
                with self.subTest(form=form, epsilon=epsilon, sigma=sigma):
                    force_field = self.force_field(raspalib.VDWParameters(type=form, parameters=parameters))
                    # the table of the pairs: row A, column B and the other way round
                    self.assertEqual(force_field.vdw_parameters[1].type, types.NONE)
                    self.assertEqual(force_field.vdw_parameters[2].type, types.NONE)
                    self.assertEqual(pair_energy(force_field, (0, 1), 3.5), 0.0)
                    # the pairs that were not given are those of the mixing rule
                    self.assertEqual(force_field.vdw_parameters[0].type, types.LENNARD_JONES)

    def test_a_given_pair_with_both_keeps_its_form(self):
        types = raspalib.VDWParameters.Type
        force_field = self.force_field(raspalib.VDWParameters(type=types.MM3, parameters=[50.0, 3.2]))
        self.assertEqual(force_field.vdw_parameters[1].type, types.MM3)
        self.assertNotEqual(pair_energy(force_field, (0, 1), 3.5), 0.0)

    def test_a_given_14_pair_of_a_zero_sigma_has_no_interaction(self):
        types = raspalib.VDWParameters.Type
        force_field = self.force_field(
            raspalib.VDWParameters(100.0, 3.0),
            binary_interactions_14=[("A", "B", raspalib.VDWParameters(type=types.MM3, parameters=[50.0, 0.0]))],
        )
        # (the regular pair is the mixed one)
        self.assertEqual(force_field.vdw_parameters[1].type, types.LENNARD_JONES)
        # the pair of the 1-4 table, row A, column B and the other way round, is the one without interaction
        self.assertEqual(len(force_field.vdw_parameters_14), 4)
        self.assertEqual(force_field.vdw_parameters_14[1].type, types.NONE)
        self.assertEqual(force_field.vdw_parameters_14[2].type, types.NONE)
        # (and the 1-4 pairs that were not given are the regular ones)
        self.assertEqual(force_field.vdw_parameters_14[0].type, types.LENNARD_JONES)
        self.assertEqual(force_field.vdw_parameters_14[3].type, types.LENNARD_JONES)

    def test_a_given_14_pair_with_both_keeps_its_form(self):
        types = raspalib.VDWParameters.Type
        force_field = self.force_field(
            raspalib.VDWParameters(100.0, 3.0),
            binary_interactions_14=[("A", "B", raspalib.VDWParameters(type=types.MM3, parameters=[50.0, 3.2]))],
        )
        self.assertEqual(force_field.vdw_parameters_14[1].type, types.MM3)
        self.assertEqual(force_field.vdw_parameters_14[2].type, types.MM3)

    def test_without_14_pairs_of_their_own_there_is_no_14_table(self):
        force_field = self.force_field(raspalib.VDWParameters(100.0, 3.0))
        self.assertEqual(len(force_field.vdw_parameters_14), 0)

    def test_a_pair_that_the_mixing_leaves_has_no_mixed_regular_interaction(self):
        # A 1-4 form that does not mix with that of the partner: the 1-4 pair was left with the regular mixed pair,
        # and a given pair did not replace it.
        types = raspalib.VDWParameters.Type
        atoms = [
            raspalib.PseudoAtom(name=name, framework_type=False, mass=15.0, charge=0.0, atomic_number=6)
            for name in ("A", "B")
        ]
        regular = [raspalib.VDWParameters(50.0, 3.0), raspalib.VDWParameters(80.0, 4.0)]
        other_form = raspalib.VDWParameters(type=types.MM3, parameters=[30.0, 3.4])
        given = raspalib.VDWParameters(type=types.LENNARD_JONES_SHIFTED_FORCE, parameters=[77.0, 3.3])
        plain = raspalib.ForceField(pseudo_atoms=atoms, parameters=regular, parameters_14=[other_form, None])
        self.assertEqual(plain.vdw_parameters[1].type, types.LENNARD_JONES)
        self.assertEqual(
            [pair.type for pair in plain.vdw_parameters_14],
            [types.MM3, types.NONE, types.NONE, types.LENNARD_JONES],
        )
        with_pair = raspalib.ForceField(
            pseudo_atoms=atoms,
            parameters=regular,
            parameters_14=[other_form, None],
            binary_interactions=[("A", "B", given)],
        )
        for table in (with_pair.vdw_parameters, with_pair.vdw_parameters_14):
            self.assertEqual([table[1].type, table[2].type], [types.LENNARD_JONES_SHIFTED_FORCE] * 2)


class SequencesThatFail(unittest.TestCase):
    def test_an_error_of_a_sequence_is_a_type_error(self):
        # the conversion of a vector or a matrix ended the interpreter when the length or an item of the sequence
        # raised: run in a process of its own
        script = """
import raspalib
class NoLength(list):
    def __len__(self): raise RuntimeError("no length")
class NoItem:
    def __len__(self): return self.n
    def __getitem__(self, i): raise RuntimeError("no item")
def no_item(n):
    bad = NoItem(); bad.n = n
    return bad
bad = [NoLength(), no_item(1), no_item(3), no_item(4)]
try:
    import numpy
    bad.append(numpy.array(1.0))
except ImportError:
    pass
calls = [
    lambda v: raspalib.Atom(position=v, charge=0.0, type=0),
    lambda v: raspalib.SimulationBox(v, raspalib.SimulationBox.SimulationBoxType.TRICLINIC),
    lambda v: raspalib.SimulationBox([v, v, v], raspalib.SimulationBox.SimulationBoxType.TRICLINIC),
    lambda v: setattr(component, "blocking_pockets", [v]),
    lambda v: raspalib.Framework.from_cif(force_field, "none.cif", number_of_unit_cells=v),
]
force_field = raspalib.ForceField(
    pseudo_atoms=[raspalib.PseudoAtom(name="C", framework_type=False, mass=16.0, charge=0.0, atomic_number=6)],
    parameters=[raspalib.VDWParameters(158.5, 3.72)])
component = raspalib.Component(force_field=force_field, component_name="C", critical_temperature=190.0,
    critical_pressure=4.6e6, acentric_factor=0.01,
    defined_atoms=[raspalib.Atom(position=(0.0, 0.0, 0.0), charge=0.0, type=0)])
for i, call in enumerate(calls):
    for value in bad:
        try:
            call(value)
        except TypeError:
            continue
        raise SystemExit(f"call {i} took {value!r}")
print("done")
"""
        environment = {**os.environ, "PYTHONPATH": os.pathsep.join(sys.path), "RASPALIB_QUIET": "1"}
        result = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, env=environment)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("done", result.stdout)


class AnAlphaOfZero(unittest.TestCase):
    def test_it_is_the_undamped_form_of_the_methods_with_a_cutoff(self):
        methods = raspalib.ForceField.ChargeMethod
        for method in (methods.WOLF, methods.DAMPED_SHIFTED_FORCE, methods.MODIFIED_SHIFTED_FORCE,
                       methods.ZERO_DIPOLE):
            with self.subTest(method=method):
                force_field = co2_force_field()
                force_field.charge_method = method
                force_field.set_ewald_parameters(alpha=0.0, number_of_wave_vectors=(0, 0, 0))
                self.assertEqual(force_field.ewald_alpha, 0.0)
                self.assertFalse(force_field.automatic_ewald)

    def test_it_is_refused_for_the_ewald_summation_and_the_plain_coulomb_interaction(self):
        methods = raspalib.ForceField.ChargeMethod
        for method in (methods.EWALD, methods.COULOMB):
            with self.subTest(method=method):
                force_field = co2_force_field()
                force_field.charge_method = method
                with self.assertRaises(ValueError):
                    force_field.set_ewald_parameters(alpha=0.0, number_of_wave_vectors=(6, 6, 6))
        with self.assertRaises(ValueError):
            force_field = co2_force_field()
            force_field.charge_method = methods.WOLF
            force_field.set_ewald_parameters(alpha=-0.1, number_of_wave_vectors=(0, 0, 0))

    def test_an_alpha_that_is_not_finite_is_refused_for_every_method(self):
        methods = raspalib.ForceField.ChargeMethod
        for method in (methods.EWALD, methods.WOLF, methods.ZERO_DIPOLE):
            for alpha in (math.inf, math.nan):
                with self.subTest(method=method, alpha=alpha):
                    force_field = co2_force_field()
                    force_field.charge_method = method
                    before = force_field.ewald_alpha
                    with self.assertRaises(ValueError):
                        force_field.set_ewald_parameters(alpha=alpha, number_of_wave_vectors=(6, 6, 6))
                    self.assertEqual(force_field.ewald_alpha, before)


if __name__ == "__main__":
    unittest.main()
