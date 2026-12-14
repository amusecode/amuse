"""
Choose the unit system used by AMUSE: the 2022 values (default) or the 2006 values.

Use ``set_unit_system`` at the top of a script, before importing anything that
loads ``amuse.units.constants``. Without it, the choice comes from the
``AMUSE_UNITSYSTEM`` environment variable, then the ``unitsystem`` key in the
``[units]`` section of an amuserc file, then the default.

The choice is made once per process, because units and constants are created
at import time.
"""

import os

from amuse.support.exceptions import AmuseException
from amuse.support.options import GlobalOptions

UNITSYSTEMS = ("2006", "2022")
DEFAULT_UNITSYSTEM = "2022"

_requested = None  # set by set_unit_system
_loaded = None  # set when amuse.units.constants is imported


def _check(name):
    if name not in UNITSYSTEMS:
        raise AmuseException("unknown unit system {0!r}, choose one of {1}".format(name, UNITSYSTEMS))
    return name


def _select():
    if _requested is not None:
        return _requested
    name = os.environ.get("AMUSE_UNITSYSTEM")
    if name is None:
        name = GlobalOptions.instance().config.get("units", "unitsystem", fallback=DEFAULT_UNITSYSTEM)
    return _check(name)


def set_unit_system(name):
    """Choose the unit system. Call it before importing amuse.units.constants."""
    global _requested
    name = _check(name)
    if _loaded is not None and name != _loaded:
        raise AmuseException(
            "the unit system is already {0!r}; call set_unit_system before importing amuse.units.constants".format(_loaded)
        )
    _requested = name


def get_unit_system():
    """Return the name of the active unit system."""
    return _loaded if _loaded is not None else _select()


def load_unit_system():
    """Called by amuse.units.constants on import; returns the selected unit system."""
    global _loaded
    _loaded = _select()
    return _loaded
