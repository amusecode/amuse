"""
This script defines the AstropyFileFormatProcessor class, which is
used to save sets to files.

Some docstrings are adopted from those in relevant Astropy methods.
Astropy is licensed under a 3-clause BSD style license,
Copyright(c) 2011-2026, Astropy Developers, all rights reserved.

Author: Qiushi Chris Tian
Created: 2026-12-16
Updated: 2026-12-16
"""

from amuse.datamodel import Grid, Particles
from amuse.io import base
from amuse.units.quantities import from_astropy

# TODO is the try-except necessary? No one calls this except for __init__
# and __init__ already checks for has_astropy
try:
    from astropy.table import QTable
    from astropy.units import Quantity as AstropyQuantity

    HAS_ASTROPY = True
except ImportError:
    HAS_ASTROPY = False


if HAS_ASTROPY:
    class AstropyFileFormatProcessor(base.FileFormatProcessor):
        """
        Process an Astropy Table file
        """

        provided_formats = ['astropy', 'ecsv', 'fits']

        def __init__(self, filename=None, set=None, format=None):
            """
            Initialize the AstropyFileFormatProcessor.

            Parameters
            ----------
            filename : str, default=None
                The name of the file to process.
            set : Particles or Grid, default=None
                The set to process.
            format : str, default=None
                The format of the file. Must be one of the values in
                `provided_formats`. TODO verify
            """
            super().__init__(filename, set, format)

        def load(self):
            """
            Load an Astropy Table file.
            """
            kwargs = {}
            if self.astropy_format is not None:
                kwargs['format'] = self.astropy_format
            if self.units is not None:
                kwargs['units'] = self.units
            if self.description is not None:
                kwargs['description'] = self.description
            t = QTable.read(self.filename, **kwargs)
            
            if 'particle' in self.type:
                if 'key' in t.colnames:
                    particle_set = Particles(keys=t['key'])
                else:
                    particle_set = Particles(len(t))
                
                for colname in t.colnames:
                    if colname == 'key': continue
                    values = t[colname]
                    if isinstance(values, AstropyQuantity):
                        values = from_astropy(values)
                    setattr(particle_set, colname, values)
                
                return particle_set

            if 'grid' in self.type:
                # TODO Need to implement loading as a Grid!
                # Need to first obtain the size
                raise NotImplementedError(
                    "Cannot load Astropy Table as a grid (for now)"
                )

            raise ValueError(
                f"Invalid type: {self.type}. "
                "Must be 'particles' or 'particle set' to load as a "
                "particle set, or 'grid' to load as a grid."
            )

        def store(self):
            """
            Store an Astropy Table file.
            """
            kwargs = {}
            if self.astropy_format is not None:
                kwargs['format'] = self.astropy_format
            if self.overwrite is not None:
                kwargs['overwrite'] = self.overwrite
            if self.serialize_method is not None:
                kwargs['serialize_method'] = self.serialize_method
            if self.write_indices is not None:
                kwargs['write_indices'] = self.write_indices

            t = self.set.as_astropy_table()
            t.write(self.filename, **kwargs)

        @base.format_option
        def astropy_format(self):
            """
            The file format specifier passed to Astropy's
            `Table.write` method as the `format` keyword.
            """
            if self.format in ('escv', 'fits'):
                return self.format
            return None

        @base.format_option
        def description(self):
            """
            List or dict of descriptions to apply to columns when
            loading a table.
            """
            return None

        @base.format_option
        def overwrite(self):
            """
            If True, overwrite the file if it exists.
            """
            return False

        @base.format_option
        def serialize_method(self):
            """
            Serialization method specifier for columns when storing a
            table.
            """
            return None

        @base.format_option
        def type(self):
            """
            Whether to load as a particle set or a grid. Default is
            particle set.
            """
            return 'particles'

        @base.format_option
        def units(self):
            """
            List or dict of units to apply to columns when loading a
            table.
            """
            return None

        @base.format_option
        def write_indices(self):
            """
            Write table indices, if defined. Default is False. Only
            available in Astropy v8.
            """
            # TODO check here if astropy>=8?
            return False
