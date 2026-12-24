"""Bond definitions are model inputs. Site snapshots use the current system coordinates."""

import json
import math
import os
from pathlib import Path
import tempfile
import unittest

os.environ.setdefault("RASPALIB_QUIET", "1")

import raspalib


EXAMPLE = Path(__file__).resolve().parents[2] / "examples/basic/12_mc_henry_coefficient_of_co2_n2_methane_in_mfi"


class BondDipoles(unittest.TestCase):
    def setUp(self):
        self.ff = raspalib.ForceField.from_file(str(EXAMPLE / "force_field.json"))
        self.co2 = raspalib.Component.from_file(self.ff, str(EXAMPLE / "CO2.json"))

    def test_guest_moments_and_detached_definitions(self):
        guest = self.co2.with_bond_dipoles([(0, 1, 1.25), (1, 2, -0.5)])
        self.assertEqual(self.co2.bond_dipoles, [])
        system = raspalib.System(
            force_field=self.ff,
            simulation_box=raspalib.SimulationBox(30.0, 30.0, 30.0),
            external_temperature=300.0,
            components=[guest],
            initial_number_of_molecules=[2],
        )
        self.assertTrue(system.has_bond_dipoles)
        self.assertEqual(system.framework_bond_dipole_sites, [])
        self.assertEqual(system.components[0].bond_dipoles, guest.bond_dipoles)
        self.assertEqual(system.components[0].with_bond_dipoles([]).bond_dipoles, [])
        sites = system.guest_bond_dipole_sites
        self.assertEqual([(a, b) for a, b, *_ in sites], [(0, 1), (1, 2), (3, 4), (4, 5)])
        for first, second in zip(sites[::2], sites[1::2]):
            self.assertAlmostEqual(math.dist(first[2], second[2]), 1.149)
            self.assertAlmostEqual(math.hypot(*first[3]), 1.25)
            self.assertAlmostEqual(math.hypot(*second[3]), 0.5)
            self.assertAlmostEqual(sum(a * b for a, b in zip(first[3], second[3])), -0.625)
            self.assertEqual(first[4], 1.0)
        self.assertTrue(math.isfinite(system.compute_total_energies().potential_energy()))
        sites.clear()
        self.assertEqual(len(system.guest_bond_dipole_sites), 4)

    def test_reversing_endpoints_and_sign_preserves_moment(self):
        guest = self.co2.with_bond_dipoles([(0, 1, 0.5), (1, 0, -0.5)])
        system = raspalib.System(
            force_field=self.ff,
            simulation_box=raspalib.SimulationBox(30.0, 30.0, 30.0),
            external_temperature=300.0,
            components=[guest],
            initial_number_of_molecules=[1],
        )
        forward, reverse = system.guest_bond_dipole_sites
        self.assertAlmostEqual(math.dist(forward[2], reverse[2]), 0.0)
        self.assertAlmostEqual(math.dist(forward[3], reverse[3]), 0.0)

    def test_framework_replication(self):
        host = raspalib.Framework.from_cif(self.ff, str(EXAMPLE / "MFI_SI.cif"), number_of_unit_cells=(2, 2, 2))
        decorated = host.with_bond_dipoles([(0, 1, -0.25)])
        self.assertEqual(host.bond_dipoles, [])
        with self.assertRaises(ValueError):
            host.with_bond_dipoles([(0, 1, 1e300)])
        self.assertAlmostEqual(decorated.bond_dipoles[0][2], -0.25)
        system = raspalib.System(
            force_field=self.ff, external_temperature=300.0, framework_components=decorated,
            components=[self.co2], initial_number_of_molecules=[0],
        )
        self.assertTrue(system.has_bond_dipoles)
        self.assertEqual(system.guest_bond_dipole_sites, [])
        self.assertEqual(len(system.framework_bond_dipole_sites), 8)
        for _, _, _, moment, scale in system.framework_bond_dipole_sites:
            self.assertAlmostEqual(math.hypot(*moment), 0.25)
            self.assertEqual(scale, 1.0)

    def test_input_units_and_validation(self):
        data = json.loads((EXAMPLE / "CO2.json").read_text())
        data["BondDipoles"] = [[0, 2, -1.5]]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "guest.json"
            path.write_text(json.dumps(data))
            guest = raspalib.Component.from_file(self.ff, str(path))
        self.assertAlmostEqual(guest.bond_dipoles[0][2], -1.5)
        for bad in [(0, 0, 1.0), (0, 3, 1.0), (0, 1, math.nan), (0, 1, math.inf), (0, 1, 1e300)]:
            with self.assertRaises(ValueError):
                guest.with_bond_dipoles([bad])
        self.assertFalse(self.ff.use_ewald_guest_polarization)
        self.ff.use_ewald_guest_polarization = True
        self.assertTrue(self.ff.use_ewald_guest_polarization)

    def test_invalid_json_definitions(self):
        data = json.loads((EXAMPLE / "CO2.json").read_text())
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "guest.json"
            for entry in [[0, 1], [-1, 1, 0.1], [1, 1, 0.1], [0, 3, 0.1], [0.5, 1, 0.1], [0, 1, 1e300]]:
                with self.subTest(entry=entry):
                    data["BondDipoles"] = [entry]
                    path.write_text(json.dumps(data))
                    with self.assertRaisesRegex(ValueError, "BondDipoles"):
                        raspalib.Component.from_file(self.ff, str(path))
