"""
Physical constants.

The values come from one of two snapshots, chosen once at import time:

* ``2022`` (default): CODATA 2022 values, as used by Astropy.
* ``2006``: the values AMUSE used before, kept for compatibility.

Select with the ``AMUSE_CODATA`` environment variable, or ``codata`` in the
``[units]`` section of an amuserc file. Switching is per process: units and
constants are created at import time, so do not mix the two versions.
"""

import os

from amuse.support.exceptions import AmuseException
from amuse.support.options import GlobalOptions

CODATA_VERSIONS = ("2006", "2022")


def _codata_version():
    version = os.environ.get("AMUSE_CODATA")
    if version is None:
        version = GlobalOptions.instance().config.get("units", "codata", fallback="2022")
    if version not in CODATA_VERSIONS:
        raise AmuseException("unknown CODATA version {0!r}, choose one of {1}".format(version, CODATA_VERSIONS))
    return version


CODATA_VERSION = _codata_version()

if CODATA_VERSION == "2006":
    from amuse.units.constants_codata2006 import *
else:
    from amuse.units.constants_codata2022 import *
