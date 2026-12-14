import unittest

from amuse.support.testing import amusetest
from amuse.units import units, si, derivedsi
from amuse.units import constants
from amuse.units.constants import CODATA_VERSION

try:
    import astropy.units as au
    from astropy.constants import codata2022 as cd, iau2015 as iau
    HAS_ASTROPY = True
except ImportError:
    HAS_ASTROPY = False

# Compare with the CODATA 2022 / IAU 2015 values pinned in Astropy, so the test
# does not change when Astropy changes its default constants.
SKIP_REASON = "needs astropy and the CODATA 2022 setting"


@unittest.skipUnless(HAS_ASTROPY and CODATA_VERSION == "2022", SKIP_REASON)
class TestAstropyConsistency(amusetest.TestCase):

    def assertSameValue(self, amuse_value, astropy_value, name, rtol=1e-12):
        error = abs(amuse_value - astropy_value) / abs(astropy_value)
        self.assertLess(error, rtol, "{0}: AMUSE {1!r} != Astropy {2!r}".format(name, amuse_value, astropy_value))

    def test_constants(self):
        pairs = [
            ("G", constants.G.number, cd.G.value),
            ("h", constants.h.number, cd.h.value),
            ("kB", constants.kB.number, cd.k_B.value),
            ("elementary_charge", constants.elementary_charge.number, cd.e.value),
            ("electron_mass", constants.electron_mass.number, cd.m_e.value),
            ("proton_mass", constants.proton_mass.number, cd.m_p.value),
            ("neutron_mass", constants.neutron_mass.number, cd.m_n.value),
            ("u", constants.u.number, cd.u.value),
            ("Avogadro_constant", constants.Avogadro_constant.number, cd.N_A.value),
            ("molar_gas_constant", constants.molar_gas_constant.number, cd.R.value),
            ("Stefan_hyphen_Boltzmann_constant", constants.Stefan_hyphen_Boltzmann_constant.number, cd.sigma_sb.value),
            ("Bohr_radius", constants.Bohr_radius.number, cd.a0.value),
            ("mag_constant", constants.mag_constant.number, cd.mu0.value),
            ("electric_constant", constants.electric_constant.number, cd.eps0.value),
            ("Rydberg_constant", constants.Rydberg_constant.number, cd.Ryd.value),
            ("fine_hyphen_structure_constant", constants.fine_hyphen_structure_constant.number, cd.alpha.value),
            ("Bohr_magneton", constants.Bohr_magneton.number, cd.muB.value),
            ("Thomson_cross_section", constants.Thomson_cross_section.number, cd.sigma_T.value),
            ("Planck_constant_over_2_pi", constants.Planck_constant_over_2_pi.number, cd.hbar.value),
            ("c", constants.c.number, cd.c.value),
            ("Wien_wavelength_displacement_law_constant", constants.Wien_wavelength_displacement_law_constant.number, cd.b_wien.value),
            ("sidereal_day", constants.sidereal_day.number, au.sday.to(au.s)),
        ]
        for name, amuse_value, astropy_value in pairs:
            self.assertSameValue(amuse_value, astropy_value, name)

    def test_units(self):
        # (AMUSE unit, SI unit name, Astropy quantity): both values are compared in SI
        si_units = {"m": si.m, "kg": si.kg, "s": si.s, "J": derivedsi.J, "W": derivedsi.W}
        pairs = [
            (units.au, "m", au.au),
            (units.parsec, "m", au.pc),
            (units.lightyear, "m", au.lyr),
            (units.yr, "s", au.yr),
            (units.day, "s", au.day),
            (units.amu, "kg", au.u),
            (units.eV, "J", au.eV),
            (units.MSun, "kg", iau.M_sun),
            (units.RSun, "m", iau.R_sun),
            (units.LSun, "W", iau.L_sun),
            (units.MJupiter, "kg", iau.M_jup),
            (units.RJupiter, "m", iau.R_jup),
            (units.MEarth, "kg", iau.M_earth),
            (units.REarth, "m", iau.R_earth),
        ]
        for amuse_unit, si_name, astropy_quantity in pairs:
            amuse_value = (1 | amuse_unit).value_in(si_units[si_name])
            astropy_value = (1 * astropy_quantity).to_value(au.Unit(si_name))
            self.assertSameValue(amuse_value, astropy_value, str(amuse_unit))
