"""
This script defines the AstropyFileFormatProcessor class, which is
used to save sets to files.

Some docstrings are adopted from those in relevant Astropy methods.
Astropy is licensed under a 3-clause BSD style license,
Copyright(c) 2011-2026, Astropy Developers, all rights reserved.
"""

from amuse.datamodel import AbstractSet, Grid, Particles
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
            Load an Astropy Table file. If format option `type` is not given,
            it will be inferred from the number of dimensions; if `type` is a
            subclass of AbstractSet, it will be used as the type of the set;
            and, if `type` is a string, it will be used to create either a
            :class:`~amuse.datamodel.Particles` or a 
            :class:`~amuse.datamodel.Grid`.
            """
            kwargs = {}
            if self.astropy_format is not None:
                kwargs['format'] = self.astropy_format
            if self.units is not None:
                kwargs['units'] = self.units
            if self.description is not None:
                kwargs['description'] = self.description
            t = QTable.read(self.filename, **kwargs)

            if self.type is None:
                # TODO detect dimension
                ...

            elif isinstance(self.type, AbstractSet):
                return self.type.from_astropy_table(t)
            
            elif isinstance(self.type, str):
                if 'particle' in self.type:
                    return Particles.from_astropy_table(t)
                elif 'grid' in self.type:
                    return Grid.from_astropy_table(t)

            raise ValueError(
                f'Invalid type: {self.type}. '
                'Must be a subclass of a set or a string.'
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
            if self.format in ('ecsv', 'fits'):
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
            return None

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
