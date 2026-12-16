"""
Physical constants.

The values come from one of two snapshots, chosen once at import time:

* ``2022`` (default): CODATA 2022 values, as used by Astropy.
* ``2006``: the values AMUSE used before, kept for compatibility.

Choose with ``amuse.units.unitsystem.set_unit_system`` before importing this module,
or with the ``AMUSE_UNITSYSTEM`` environment variable, or with ``unitsystem`` in the
``[units]`` section of an amuserc file. Switching is per process: units and
constants are created at import time, so do not mix the two versions.
"""

from amuse.units.unitsystem import UNITSYSTEMS, load_unit_system

UNITSYSTEM = load_unit_system()

if UNITSYSTEM == "2006":
    from amuse.units.constants_2006 import *
else:
    from amuse.units.constants_2022 import *
