from amuse.support.testing import amusetest
from amuse.units import units
from amuse.units.constants import *


class TestConstants(amusetest.TestCase):

    def test1(self):
        self.assertAlmostEqual(h.value_in(units.J*units.s), 6.6e-34, 35)
        self.assertAlmostEqual(c.value_in(units.m/units.s), 299792458.0, 7)

    def test2(self):
        self.assertAlmostEqual(h, 6.6e-34 | units.J*units.s, 35)
        self.assertAlmostEqual(c, 299792458.0 | units.m/units.s, 7)

    def test3(self):
        self.assertAlmostRelativeEquals(
            Planck_length**2,
            hbar * G / c**3, 5)
        self.assertAlmostRelativeEquals(
            Planck_mass**2,
            hbar * c / G, 5)
        self.assertAlmostRelativeEquals(
            Planck_time**2,
            hbar * G / c**5, 5)

    def test4(self):
        self.assertAlmostRelativeEquals(Rydberg_constant_times_hc_in_J, 1 | units.Ry, 7)
        self.assertAlmostRelativeEquals(2 * h * Rydberg_constant,
            fine_hyphen_structure_constant**2 * electron_mass * c, 7)
        self.assertAlmostRelativeEquals(fine_hyphen_structure_constant,
            elementary_charge**2 / (2 * h * c * electric_constant), 7)


class TestUnitSystemSelection(amusetest.TestCase):
    # the version is chosen at import time, so each check runs in a fresh interpreter

    def run_with(self, version, code):
        import os, subprocess, sys
        env = dict(os.environ, AMUSE_UNITSYSTEM=version)
        result = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True)
        return result

    def run_code(self, code):
        import os, subprocess, sys
        env = {k: v for k, v in os.environ.items() if k != "AMUSE_UNITSYSTEM"}
        return subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True)

    def result_line(self, result):
        # AMUSE prints a citation banner on exit, so pick the marked line
        return [line for line in result.stdout.splitlines() if line.startswith("RESULT")][0].split()[1:]

    def test1(self):
        code = "from amuse.units import units, constants; print('RESULT', constants.G.number, (1 | units.MSun).value_in(units.kg))"
        self.assertEqual(self.result_line(self.run_with("2006", code)), ["6.67428e-11", "1.98892e+30"])
        self.assertEqual(self.result_line(self.run_with("2022", code)), ["6.6743e-11", "1.988409870698051e+30"])

    def test2(self):
        result = self.run_with("1999", "import amuse.units.constants")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("unknown unit system", result.stderr)

    def test3(self):
        # set_unit_system in the script overrides the environment variable
        code = ("from amuse.units.unitsystem import set_unit_system; set_unit_system('2006')\n"
                "from amuse.units import units, constants; print('RESULT', constants.G.number)")
        result = self.run_with("2022", code)
        self.assertEqual(self.result_line(result), ["6.67428e-11"])

    def test4(self):
        # calling set_unit_system after the constants are loaded, with another system, is an error
        code = ("from amuse.units import constants\n"
                "from amuse.units.unitsystem import set_unit_system; set_unit_system('2006')")
        result = self.run_code(code)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("already", result.stderr)

    def test5(self):
        # the same system after loading is fine
        code = ("from amuse.units import constants\n"
                "from amuse.units.unitsystem import set_unit_system, get_unit_system; set_unit_system('2022')\n"
                "print('RESULT', get_unit_system())")
        self.assertEqual(self.result_line(self.run_code(code)), ["2022"])
