"""
Show which unit system is active and how some values differ between them.

Usage:

    python -m amuse.examples.unit_systems 2022
    python -m amuse.examples.unit_systems 2006
    AMUSE_UNITSYSTEM=2006 python -m amuse.examples.unit_systems
"""

import sys

from amuse.units.unitsystem import set_unit_system

# The unit system must be set before amuse.units.constants is imported.
# Without an argument, the environment variable or amuserc setting applies.
if len(sys.argv) > 1:
    set_unit_system(sys.argv[1])

from amuse.units import constants, units, si  # noqa: E402

print("Active unit system:", constants.UNITSYSTEM)
print()

print("Units (in SI):")
for name, unit, si_unit in [
    ("yr", units.yr, si.s),
    ("pc", units.parsec, si.m),
    ("au", units.au, si.m),
    ("MSun", units.MSun, si.kg),
    ("REarth", units.REarth, si.m),
]:
    print("  {0:8s} {1!r}".format(name, (1 | unit).value_in(si_unit)))

print()
print("Constants (in SI):")
for name, value in [
    ("G", constants.G),
    ("h", constants.h),
    ("c", constants.c),
    ("elementary_charge", constants.elementary_charge),
]:
    print("  {0:18s} {1}".format(name, value))
