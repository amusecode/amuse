"""
Physical constants.

The values come from one of two snapshots, chosen once at import time:

* ``2022`` (default): CODATA 2022 values, as used by Astropy.
* ``2006``: the values AMUSE used before, kept for compatibility.

Select with the ``AMUSE_UNITSYSTEM`` environment variable, or ``unitsystem`` in the
``[units]`` section of an amuserc file. Switching is per process: units and
constants are created at import time, so do not mix the two versions.
"""

import os

from amuse.support.exceptions import AmuseException
from amuse.support.options import GlobalOptions

UNITSYSTEMS = ("2006", "2022")


def _unitsystem():
    version = os.environ.get("AMUSE_UNITSYSTEM")
    if version is None:
        version = GlobalOptions.instance().config.get("units", "unitsystem", fallback="2022")
    if version not in UNITSYSTEMS:
        raise AmuseException("unknown unit system {0!r}, choose one of {1}".format(version, UNITSYSTEMS))
    return version


UNITSYSTEM = _unitsystem()

if UNITSYSTEM == "2006":
    from amuse.units.constants_2006 import *
else:
    from amuse.units.constants_2022 import *
