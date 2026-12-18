Adding a C++ N-Body Code to AMUSE from Start to Finish
======================================================

In this tutorial, we will create an interface from scratch for the
TIdal DYnamics of Multi-body ExtraSolar Systems code, or
`TIDYMESS <https://doi.org/10.48550/arXiv.2209.03955>`_,
written by Dr. Tjarda Boekholt and Dr. Alexandre Correia. This code implements
detailed tidal forces into an N-body code to track the deformation of bodies.
This community code has already been implemented into AMUSE so you
can follow along this tutorial.

.. NOTE::

    In this guide, TIDYMESS refers to the standalone simulation package,
    while ``Tidymess`` refers to the TIDYMESS code inside of AMUSE.


Getting Started
~~~~~~~~~~~~~~~

This tutorial assumes you have a working amuse or amuse development build,
preferably in seperated environment (virtualenv, venv or conda etc).
Please ensure that amuse is set up correctly, this can be verified by running the
``amusifier`` .

.. code-block:: bash

    amusifier --help


Naming our project
------------------
PEP-8 naming conventions for classes follows PascalCase, so we will name our project ``Tidymess``.


Creating the initial directory structure
----------------------------------------
To start, we need to create the directory structure for ``Tidymess``, along with the
necessary files to build our interface. The fastest method to setup the directory is
by using the ``amusifier`` script with ``--mode=dir``.

Since TIDYMESS is a native C++ code with no other dependencies, we will specify
``--type=c``, but the ``amusifier`` can also build the interface directory for
``f90`` and ``python`` codes. Make sure you run the ``amusifier`` in the ``amuse/src/`` directory.

.. code-block:: bash

    cd amuse/src/
    amusifier --type=c --mode=dir Tidymess

Having run the ``amusifier``, we now have our new directory in ``amuse/src/amuse_tidymess``.
There should be all the required folders for building our interface, as well as a few code
stubs to expand upon.


Building the code
~~~~~~~~~~~~~~~~~
Before we start working on the interface, we should try to install and compile TIDYMESS
inside of ``AMUSE``.


Defining dependencies
---------------------
The AMUSE build system needs to know what packages and libraries our project depends on.
Navigate to ``amuse_tidymess/packages/amuse_tidymess.amuse_deps``, which is where we define every
dependency we will need. By default it will look like:

.. code-block:: text

   c c++ fortran java python cmake install download mpi openmp cuda opencl x11 opengl blas lapack gsl gmp mpfr fftw hdf5 netcdf4

Since ``TIDYMESS`` is a standalone C++ code, we can delete most of those and simplify our dependencies to:

.. code-block:: text

   c++

To test that we did everything properly, we can run ``./setup`` from the top-level directory of AMUSE

.. code-block:: text

    > cd amuse/
    > ./setup

    Checking for dependencies, one moment please...

    *** Configuration complete ***
    Detected features: c c++ fortran python python-dev gmake cmake install
    download patch tar unzip gunzip bunzip2 unxz perl bison mpi openmp blas
    lapack gsl gmp mpfr fftw libz hdf5 netcdf4 qhull healpix-cxx

    ** Enabled packages **

    Packages marked i) are currently installed.

    i) amuse-framework           amuse-hop                 amuse-petar
       amuse-aarsethzare         amuse-huayno-openmp       amuse-ph4
       amuse-adaptb              amuse-huayno              amuse-phantom
       amuse-athena              amuse-kepler              amuse-phigrape
       amuse-bhtree              amuse-kepler-orbiters     amuse-rebound
       amuse-brutus              amuse-krome               amuse-sakura
       amuse-bse                 amuse-mameclot            amuse-seba
       amuse-capreole            amuse-mercury             amuse-secularmultiple
       amuse-evtwin              amuse-mesa-r15140         amuse-sei
       amuse-fastkick            amuse-mesa-r2208          amuse-simplex
       amuse-fi                  amuse-mi6                 amuse-smalln
       amuse-fractalcluster      amuse-mikkola             amuse-sphray
       amuse-gadget2             amuse-mmams               amuse-sse
       amuse-galactics           amuse-mobse               amuse-symple
       amuse-galaxia             amuse-mocassin            amuse-tidymess
       amuse-halogen             amuse-mosse               amuse-tupan
       amuse-hermite             amuse-mpiamrvac           amuse-twobody
       amuse-hermite-grx         amuse-nbody6xx            amuse-vader

We can see that the AMUSE framework is correctly installed, indicated by the ``i)`` symbol. We can
also see our package ``amuse-tidymess`` is listed meaning the AMUSE build system now knows of our project
and we are ready to move on!


Setting up Autoconf
-------------------
We now need to determine what compilers and libraries are on the system and how to use them. For this we will edit
the ``configure.ac`` file in ``amuse_tidymess/support/``. This file contains a set of macros which will
detect the tools and libraries needed to build our package. The template should contain all the macros
needed for our package, so its just a matter of deleting what we don't need. Delete any comment prefaced
with ``#####``, but only after following the direction of the comment. Since TIDYMESS is a native C++ code,
most of the optional macros can be deleted, especially the ones related to external libraries like ``CUDA``,
``MPI``, ``FFTW``, etc... The only optional macros we will keep are ``AMUSE_LIB_STOPCOND()`` for enabling stopping
conditions in our project, as well as ``AMUSE_DOWNLOAD()`` and ``AC_CHECK_TOOL(TAR, tar)`` for dynamically
downloading TIDYMESS from github into our project when the user tries to install it (so we don't need to package
the source code directly into AMUSE).

Once ``configure.ac`` is setup correctly, we can edit ``config.mk.in``, and remove any unneeded variables
as well as any ``#####`` comment. This file is a template for ``config.mk``, which will contain a description
of all the compiler and library variables needed for our package. Just like ``configure.ac``, the only optional variables
we will keep are again related to the ``STOPCOND`` library and downloading our package.

Once these files are cleaned up, run ``autoreconf`` to (re)create the ``configure`` script, then run
``./configure``. This will test the detection and check for errors. As a sanity check, run ``cat config.mk``
and ensure that there are no ``@VARIABLE@`` symbols left! If there are, check that ``configure.ac`` and
``config.mk.in`` were setup correctly.

.. code-block:: text

    > cd amuse/src/amuse_tidymess/support/
    > autoreconf
    > ./configure
    > cat config.mk

    # Compilers
    CXX = arm64-apple-darwin20.0.0-clang++

    MPICXX = mpicxx

    CPU_COUNT = 8

    # Tools
    AR = arm64-apple-darwin20.0.0-ar
    RANLIB = arm64-apple-darwin20.0.0-ranlib
    DOWNLOAD = curl -L
    TAR = tar

    # AMUSE framework libraries
    STOPCOND_CFLAGS =  -I/Users/astro/miniconda3/envs/tidymess/include
    STOPCOND_LIBS = -lstopcond

.. WARNING::

    Make sure the the ``amuse_tidymess/support/shared/`` folder is a symlink to ``amuse/support/shared/``
    to ensure that there is no code duplication in the codebase, and that bug fixes are propagated to each
    package automatically. This should be done automatically by the ``amusifier`` but can be a source of bugs
    if not setup correctly. You can verify it with:

    .. code-block:: console

        > cd amuse/src/amuse_tidymess/support/
        > ls -l

    You should see:

    .. code-block:: text

        lrwxr-xr-x  1 user user  24 May 13 16:16 shared -> ../../../support/shared/


Setting up the Makefile
~~~~~~~~~~~~~~~~~~~~~~~
The ``amusifier`` already created our ``Makefile``
for us in ``src/amuse_tidymess/``, which has most of the code we will need for this step. The ``Makefile``
has several responsibilities: downloading and patching the community code source, compiling it into a static library,
and linking that library with the auto-generated worker stub to produce the ``tidymess_worker``.


Downloading and patching the source
-----------------------------------
AMUSE does not bundle community code sources. The ``Makefile`` downloads a
pinned release at install time, which decouples AMUSE from upstream changes.
Three edits are needed:

1. Set ``VERSION`` to the upstream commit hash or tag.
2. Set the URL in the ``tidymess.tar.gz`` rule to match the upstream archive.
3. Set the extraction target. This rule unpacks the archive and moves the
   resulting directory into ``src/``. The extracted directory is named
   ``tidymess-$(VERSION)``, so the generated target
   ``src/tidymess-$(VERSION)`` changes with every version. Renaming it with
   ``mv`` to the fixed name ``src/tidymess`` keeps all later paths
   independent of ``VERSION``.

.. code-block:: make

    VERSION = 4f97bfe11e8c638fdda744ca288e57565efe718a

    tidymess.tar.gz:
        $(DOWNLOAD) https://github.com/tidymess-code/tidymess/archive/$(VERSION).tar.gz >$@

    src/tidymess: tidymess.tar.gz
        tar xf $<
        mv tidymess-$(VERSION) src/tidymess

If for some reason the source code needs to be modified, the ``Makefile`` allows us to
include ``.patch`` files to override the source code. Tidymess needs no patches, so we can
safely skip this step.


Selecting compiler flags
------------------------
The generated ``Makefile`` adds the flags and libraries of every dependency
AMUSE supports (``DEPFLAGS`` for compilation, ``LDLIBS`` for linking). The
values come from ``config.mk``, which ``./configure`` generates. Edits:

1. Delete every dependency the code does not use. Each retained one adds a
   link-time requirement and can fail the build on systems lacking that library.
   Since Tidymess has no external libraries, delete any flag related to CUDA,
   GSL, GMP, FFTW, etc...
2. Keep only the variants matching the code's language. TIDYMESS is a C++ code
   so any Fortran related flags should be deleted.
3. Append ``DEPFLAGS`` to the variable matching the compiler: ``CXXFLAGS``
   for C++ (the template uses ``CFLAGS``).
4. Remove linker-related lines the code does not need (``LDLIBS``).
   We keep ``STOPCOND`` to support AMUSE stopping conditions.

.. code-block:: make

    DEPFLAGS += $(STOPCOND_CFLAGS)
    CXXFLAGS += $(DEPFLAGS)

    LDLIBS += -lm $(STOPCOND_LIBS)


Building the static library
---------------------------

.. code-block:: make

    CODELIB = src/libtidymess.a

    .PHONY: $(CODELIB)
    $(CODELIB): | src/tidymess
        $(MAKE) -C src -j $(CPU_COUNT) all

- ``CODELIB``: path of the static library, relative to this ``Makefile``.
- ``.PHONY``: the outer ``Makefile`` cannot see which files the inner build
  depends on. Marking the library phony forces ``make -C src`` to run on every
  invocation. The inner ``Makefile`` then decides what to recompile.
- ``| src/tidymess``: an order-only prerequisite. Normally, ``make`` rebuilds a target whenever one
  of its prerequisites is newer than the target. An order-only prerequisite only
  has to exist before the recipe runs, and its timestamp is ignored. In our case,
  this means we will only redownload the source code if it is missing. This is very important
  as otherwise any local edits would be overwritten when compiling!
- ``-j $(CPU_COUNT)``: compile in parallel.


The inner Makefile
------------------
The outer ``Makefile`` delegates compilation to a second ``Makefile`` in
``src/amuse_tidymess/src/``. The ``amusifier`` also generates this one. It
must provide:

- ``all``: builds the static library ``libtidymess.a`` in ``src/``.
- ``clean``: removes the build products.

.. code-block:: make

    CFLAGS   += -Wall -g
    CXXFLAGS += $(CFLAGS)

    CODELIB := libtidymess.a

    SRCDIR := tidymess/integrator/src
    INCDIR := tidymess/integrator/include

    SRC := $(wildcard $(SRCDIR)/*.cpp)
    CODEOBJS := $(SRC:$(SRCDIR)/%.cpp=%.o)

    all: $(CODELIB)

    clean:
    	rm -f *.o *.a

    distclean: clean

    $(CODELIB): $(CODEOBJS)
    	rm -f $@
    	$(AR) -ruv $@ $(CODEOBJS)
    	$(RANLIB) $@

    %.o: $(SRCDIR)/%.cpp
        $(CXX) $(CXXFLAGS) -c -o $@ -I$(INCDIR) $<

TIDYMESS keeps its sources and headers in separate directories inside the
downloaded tree. ``SRCDIR`` tells ``make`` where to find the ``.cpp`` files,
and ``INCDIR`` is passed to the compiler with ``-I`` so that ``#include``
directives resolve. Both are relative to the inner ``Makefile`` and must be
adapted to the layout of the community code.


Building the worker
-------------------
The worker is the executable AMUSE spawns to communicate with the community
code. Building it takes three steps.

1. Generate the stub. ``amusifier`` reads ``interface.py`` and writes
   ``tidymess_worker.h`` and ``tidymess_worker.cc``. Both are rebuilt when
   ``interface.py`` changes.
2. ``tidymess_worker.o`` compiles the stub. ``interface.o``
   compiles ``interface.cc``, which implements the functions the stub calls.
   Its ``-I`` flag must point to the code's headers. It depends on
   ``| src/tidymess`` so that the headers exist before compilation.
3. Link. ``tidymess_worker`` combines both objects with ``$(CODELIB)``.

.. code-block:: make

    # Building the workers
    tidymess_worker.h: interface.py
    	amusifier --type=h interface.py TidymessInterface -o $@

    tidymess_worker.cc: interface.py
    	amusifier --type=c interface.py TidymessInterface -o $@

    tidymess_worker.o: tidymess_worker.cc tidymess_worker.h
    	$(MPICXX) -c -o $@ $(CXXFLAGS) $<

    tidymess_worker: interface.o tidymess_worker.o $(CODELIB)
    	$(MPICXX) -o $@ $(LDFLAGS) $^ $(LDLIBS)

    interface.o: interface.cc tidymess_worker.h | src/tidymess
    	$(MPICXX) -o $@ -c -I src/tidymess/integrator/include $(CXXFLAGS) $<


Package targets
---------------
The worker is the executable AMUSE spawns to communicate with the community
code.

.. code-block:: make

    # Which packages contain which workers?
    amuse-tidymess_contains: tidymess_worker

    # Building and installing packages
    develop-%: %_contains
    	support/shared/uninstall.sh $*
    	python -m pip install -e packages/$*

    install-%: %_contains
    	support/shared/uninstall.sh $*
    	python -m pip install packages/$*

    package-%: %_contains
    	python3 -m pip install -vv --no-cache-dir --no-deps --no-build-isolation --prefix ${PREFIX} packages/$*

    test-%:
    	cd packages/$* && pytest

    # Cleaning up
    .PHONY: clean
    clean:
	$(MAKE) -C src clean
	rm -rf *.o *worker*

    .PHONY: distclean
    distclean: clean
	rm -f support/config.mk support/config.log support/config.status
	rm -rf support/autom4te.cache

- ``amuse-tidymess_contains``: lists the workers the package ships. For multi-worker packages, list each worker here.
  It guarantees the workers are built before ``pip`` installs the package.
- ``install`` and ``develop`` rules allow for both regular and develop install of the package. A develop install
  means you do not need to recompile the code if any Python changes are made to either AMUSE or our interface.


Creating the Interfaces
~~~~~~~~~~~~~~~~~~~~~~~

With TIDYMESS compiled into AMUSE, we can begin creating the interfaces. An AMUSE community code is accessed
through two interfaces:

- **Python interface** (``interface.py``): what the user calls, e.g. ``tidymess.evolve_model``.
- **Native interface** (``interface.cc``): written in the language of the community code (here C++).
  It calls the code or accesses its data.

A user call is handled as follows:

1. The user calls a method of the Python interface.
2. AMUSE translates the call (arguments, units, particle sets) and sends it to the worker, a separate process
   that is built from the native interface and the community code.
3. The worker executes the matching native function, which calls the code or reads/writes its data.
4. The return values travel back to the Python interface, and hence back to the user.

The first step is writing the Python interface.

Our job is therefore to map the TIDYMESS functions onto the AMUSE interface functions. The amusifier has already
generated stubs for both files: ``interface.py`` (Python interface) and ``interface.cc`` (native interface).

Defining the Python interface
-----------------------------

``interface.py`` defines two classes:

- ``TidymessInterface``: declares the functions that exist in the native interface, with their argument and
  return types. This is the bridge to the worker, and is responsible for sending unitless values to the native interface.
- ``Tidymess``: the class the user instantiates. Wraps ``TidymessInterface`` and defines the methods, parameters
  and properties of the code, the units, and how ``amuse.datamodel.particles`` map onto the code.


.. _standard-interfaces:

Choosing a standard interface
-----------------------------

Community codes are all unique and depend on diverse libraries and programming languages. To make them
interchangeable, AMUSE defines *standard interfaces*: sets of interface functions that each code of a
given type is mapped onto. This way, AMUSE users do not need to learn how to use each code, but rather only
the AMUSE framework. It is our job to figure out how to map TIDYMESS to these interface methods.

The first decision is which type of code is being added. AMUSE provides predefined standard interfaces to inherit from:

+--------------------------------------------------------------+---------------------------------------------------+
| Interface:                                                   | Example codes:                                    |
+--------------------------------------------------------------+---------------------------------------------------+
| :ref:`GravitationalDynamicsInterface <gravity_interface>`:   | N-body: ``Tidymess``, ``Ph4``, ``Huayno``, ``Fi`` |
+--------------------------------------------------------------+---------------------------------------------------+
| :ref:`HydrodynamicsInterface <hydrodynamics_interface>`:     | Hydro: ``Capreole``                               |
+--------------------------------------------------------------+---------------------------------------------------+
| MagnetoHydrodynamicsInterface                                | Magneto Hydro: ``Athena``                         |
+--------------------------------------------------------------+---------------------------------------------------+
| :ref:`StellarEvolutionInterface <stellar_evol_interface>`:   | Stellar: ``MESA``, ``EVtwin``, ``SeBa``           |
+--------------------------------------------------------------+---------------------------------------------------+
| ChemicalEvolutionInterface                                   | Chemistry: ``Krome``, ``Uclchem``, ``KromeSph``   |
+--------------------------------------------------------------+---------------------------------------------------+

Inheriting from a standard interface provides most of the required interface functions, so we do not have to
declare them ourselves. ``TIDYMESS`` is an N-body code and therefore inherits from the gravitational dynamics
interface.


Minimal starting point
----------------------

Below is a minimal starting point for our Nbody code interface. Note that this was slightly modified
from the ``interface.py`` automatically generated by the ``amusifier`` script.

.. code-block:: python

    from amuse.community.interface.gd import (
        GravitationalDynamics,
        GravitationalDynamicsInterface,
    )
    from amuse.community.interface.stopping_conditions import (
        StoppingConditionInterface,
        StoppingConditions,
    )
    from amuse.rfi.core import (
        CodeInterface,
        LegacyFunctionSpecification,
        legacy_function,
        remote_function,
    )
    from amuse.support.literature import LiteratureReferencesMixIn


    class TidymessInterface(
        CodeInterface,
        LiteratureReferencesMixIn,
        GravitationalDynamicsInterface,
        StoppingConditionsInterface,
    ):
        """
        Tidymess is a N-Body code with tides.

        .. [#] Boekholt & Correia (MNRAS 2023, vol. 522, pp. 2885–2900)
        """
        include_headers = ["tidymess_worker.h", "stopcond.h"]

        def __init__(self, **keyword_arguments):
            CodeInterface.__init__(
                self, name_of_the_worker="tidymess_worker", **keyword_arguments
            )
            LiteratureReferencesMixIn.__init__(self)


    class Tidymess(GravitationalDynamics):
        def __init__(self, convert_nbody=None, **options):
            super().__init__(
                self, TidymessInterface(**options), convert_nbody, **options
            )
            self.stopping_conditions = StoppingConditions(self)


Low-level Python Interface: ``TidymessInterface``
-------------------------------------------------

The low level Python interface acts like a bridge between the the user and underlying native interface.
Here, every method in the public API of our code must be defined as a ``legacy_function``. We can inherit
a set of useful standard interfaces to avoid having to redefine every function.

- ``CodeInterface``: Abstract base class for all AMUSE interfaces. Required for
  managing the code worker, channels, and communication between the python interface and the native interface.
- ``GravitationalDynamicsInterface``: Base class for stellar dynamics in AMUSE. Useful for managing
  particles acting under gravity.
- ``LiteratureReferenceMixIn``: Adds citations to your interface which are displayed each time someone
  uses your code. Each ``.. [#]`` adds a new citation. For a detailed explanation,
  see the :ref:`literature references guide<literature-references-guide>`.


Defining Legacy Functions
^^^^^^^^^^^^^^^^^^^^^^^^^

Having inherited from the ``GravitationalDynamicsInterface``, we need to define only the functions
specific to TIDYMESS. There is one exception to this rule: we must redefine any function whose
signature does not match with TIDYMESS. For example, ``new_particle`` by default has the input
parameters ``mass``, ``x``, ``y``, ``z``, ``vx``, ``vy``, ``vz``, and ``radius``. Tidymess particles
have all of these attributes, in addition to the tidal paramters ``xi``, ``kf``, ``tau``, ``wx``,
``wy``, ``wz``, and ``a_mb``. We unfortunately will have to redefine some but not all of the
inherited functions. Below is typical syntax for defining a ``legacy_function``.

.. code-block:: python

    particle_attributes = [
        'mass',
        'radius',
        'x', 'y', 'z',
        'vx', 'vy', 'vz',
        'xi', 'kf', 'tau',
        'wx', 'wy', 'wz',
        'a_mb'
    ]

    @legacy_function
    def new_particle():
        """Add a particle to Tidymess."""
        function = LegacyFunctionSpecification()
        function.can_handle_array = True
        function.addParameter('index_of_the_particle', dtype='i', direction=function.OUT)
        for name in particle_attributes:
            function.addParameter(name, dtype='d', direction=function.IN)
        function.result_type = 'i'
        function.result_doc = """
        0 - OK
            particle was created and added to Tidymess
        -1 - ERROR
            particle could not be created
        """
        return function


- The ``@legacy_function`` decorator is required for the method to work within AMUSE.
- ``can_handle_array`` allows AMUSE to send over arrays for lower overhead during communication.
- For each parameter (``x``, ``mass``, etc), add it via the ``addParameter`` method. The first
  argument specifies the name of the parameter, the second the dtype and the third the direction.
  Direction signifies whether the parameter is an input or an output.
- All ``legacy_functions`` mirror C type functions and therefore return a status code (int).
  This is indicated by ``result_type``.

For functions unique to TIDYMESS (i.e. functions that are not implemented in a standard interface),
it is possible to use the simplified ``legacy_function`` interface, or a ``remote_function``.
For more information, see :ref:`simplified interface function definitions <simplified_interface_function>`.

.. code-block:: python

    @remote_function
    def get_roche_mode():
        """
        Retrieve Tidymess roche mode parameter.

        Returns
        -------
        roche_mode : int
            Roche mode parameter: 0=off, 1=flag, 2=exception.
        """
        returns (roche_mode='i')


High-level Python Interface: ``Tidymess``
-----------------------------------------

The high level Python interface acts as the public API for users using our ``Tidymess`` code. Any legacy function
defined in ``TidymessInterface`` must also be defined in ``Tidymess``. However, this time we must choose the role
of each legacy function. High level interfaces sort each legacy function as either a method, parameter, or property.
We also define how particle sets are managed, as well as the AMUSE state model. This is also where you can define the
units of the inputs of each legacy function. Just like the ``TidymessInterface``, we can also inherit a set of interfaces
to avoid redefining certain functions:


- ``GravitationalDynamics``: Base class which provides useful methods, parameters, and properties for any
  gravitational dynamics code. This avoids having to redefine methods like ``delete_particle`` and ``evolve_model``
  which typically will never have to be redefined by the user (as opposed to ``new_particle`` which might take
  unique inputs depending on the code).
- ``StoppingConditions`` allows your interface to recognize AMUSE stopping conditions (e.g. particle collision, supernova)
  and halt the simulation gracefully to avoid the code crashing. You can learn more about them :ref:`here<stopping-conditions>`.


Adding an Interface Converter
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

AMUSE distinguishes physical units from dimensionless N-body units. Converters translate between the two.
To support one, pass it through the constructor of your high-level class (e.g. ``Tidymess``).
AMUSE handles the rest, provided units are defined correctly (see :ref:`here<defining-methods-parameters-properties>`).

For codes where N-body units are meaningless or inputs require specific units (e.g. chemical evolution),
raise an error if a converter is supplied.

.. code-block:: python

    class Tidymess(GravitationalDynamics):
        def __init__(self, convert_nbody=None, **options):
            super().__init__(
                self, TidymessInterface(**options), convert_nbody, **options
            )


Rejecting a converter:

.. code-block:: python

    class Uclchem(ChemicalEvolution, ChemNumberDensityTemperature):
        """Uclchem is a gas-grain chemical code for astrochemical modelling."""
        def __init__(self, unit_converter=None, **options):

            if unit_converter is not None:
                raise ValueError('Uclchem uses predefined units')


.. _defining-methods-parameters-properties:

Defining Methods, Parameters, and Properties
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Every ``legacy_function`` and ``remote_function`` in the low-level interface must be declared
in the high-level interface as a method, parameter, or property.

- **Methods**: callable actions or queries
- **Parameters**: run-time configuration values, usually set before particles are added
  (e.g. code.parameters.timestep_parameter = 0.1). Typically a single value each.
- **Properties**: read-only simulation attributes (e.g. total energy, total mass). Not user-settable
  (e.g., to change the total mass, you would have to add or remove particles from the code).

As mentioned, every ``legacy_function`` and ``remote_function`` defined in the low-level Python interface
must be declared as either a method, parameter, or a property in the high-level Python interface.
Parameters are run time configuration constants, i.e. options that are set before particles are added to the
code that stay constant throughout the simulation unless changed. Typically parameters should only take in one value (e.g.,
``code.parameters.timestep_parameter = 0.1``). Properties are read only attributes of the simulation,
such as the total energy or the total mass and cannot be set directly by the user (for example, to change the
total mass, add or remove particles from the code).


**Defining Methods**:

Methods expose low-level functions on the high-level class, with units attached to arguments and
return values. Declare them in ``define_methods``:

- Call the parent's ``define_methods`` first to inherit the standard methods
  (e.g. ``GravitationalDynamics.define_methods``).
- Pass one unit per argument, in order, then one unit per return value.
- Always end the return tuple with ``handler.ERROR_CODE``, so AMUSE can raise an exception
  on non-zero return codes (see :ref:`defining the native interface<native-interface-guide>` for more information on error codes).
- Use ``handler.NO_UNIT`` for dimensionless values and ``handler.INDEX`` for particle indices.
- You don't need to redefine methods inherited from the :ref:`standard interfaces<standard-interfaces>`. In
  this case, we must redefine ``new_particle`` since TIDYMESS particles have nonstandard inputs but we don't
  need to redefine methods such as ``evolve_model``, ``delete_particle``, ``get_mass``, etc... since the Tidymess
  versions do not deviate from the template versions.
- Functions defined as ``remote_function`` with units in their signature (see :ref:`parameters <defining-parameters>`)
  do not need a ``handler.add_method`` entry. Only add one if the unit is not declared at the low level.

.. code-block:: python

    def define_methods(self, handler):
        GravitationalDynamics.define_methods(self, handler)
        handler.add_method(
            'new_particle',
            (
                nbody_system.mass,
                nbody_system.length,
                nbody_system.length,
                nbody_system.length,
                nbody_system.length,
                nbody_system.speed,
                nbody_system.speed,
                nbody_system.speed,
                handler.NO_UNIT,
                handler.NO_UNIT,
                nbody_system.time,
                1 / nbody_system.time,
                1 / nbody_system.time,
                1 / nbody_system.time,
                nbody_system.time,
            ),
            (handler.INDEX, handler.ERROR_CODE)
        )
        handler.add_method(
            'get_xi',
            (handler.INDEX,),
            (handler.NO_UNIT, handler.ERROR_CODE,)
        )


.. _defining-parameters:

**Defining Parameters**:

Parameters are declared in ``define_parameters``. Each one maps a getter/setter pair of low-level
functions to a user-facing name.

- Call the parent's ``define_parameters`` first to inherit the standard parameters
  (e.g. ``GravitationalDynamics.define_parameters``).
- ``add_method_parameter`` arguments, in order:
  - Getter function name (``'get_dt_const'``).
  - Setter function name (``'set_dt_const'``).
  - Public name (``'dt_const'``), accessed as ``code.parameters.dt_const``.
  - Description string, shown in the parameter listing and docs.
- Keyword arguments:
  - ``default_value``: value (with unit) applied at initialization.
  - ``is_vector``: ``True`` if the parameter holds multiple values (e.g. a 3-vector).
  - ``must_set_before_get``: ``True`` if the getter fails until the parameter has been set.
  - Units for the getter and setter can be declared in either place:

    - **High-level interface** (``define_methods``): attach units with ``handler.add_method``.
    - **Low-level interface** (``remote_function``): attach units in the function signature. This is the
      simplest option for functions unique to your code. No ``handler.add_method`` entry is then needed.

- ``default_value`` units must match the units declared by whichever method you used above.

.. note::

    If a parameter has units, they must be declared on **both** its getter and its setter in the low-level
    Python interface. Omitting them from either one gives a unitless value on that side and breaks the parameter.

    Declare units in a ``remote_function`` by appending ``| unit`` to the dtype:

    .. code-block:: python

        from amuse.units import nbody_system

        @remote_function
        def get_dt_const():
            """
            Retrieve Tidymess constant dt parameter.

            Only applicable if `dt_mode = 0`.

            Returns
            -------
            dt_const : float
                Constant dt value.
            """
            returns (dt_const='d' | nbody_system.time)

        @remote_function
        def set_dt_const(dt_const='d' | nbody_system.time):
            """
            Set Tidymess constant dt parameter.

            Only applicable if `dt_mode = 0`.

            Parameters
            ----------
            dt_const : float
                Constant dt value.
            """
            returns ()


.. code-block:: python

    def define_parameters(self, handler):
        """Define Tidymess parameters"""
        GravitationalDynamics.define_parameters(self, handler)
        handler.add_method_parameter(
            'get_dt_const',
            'set_dt_const',
            'dt_const',
            'constant time step',
            default_value=0.015625 | nbody_system.time,
            is_vector=False,
            must_set_before_get=False,
        )


**Defining Properties**:

Properties are declared in ``define_properties``. They are read-only, so only a getter is mapped.

- Call the parent's ``define_properties`` first (e.g. ``GravitationalDynamics.define_properties``).
- ``add_property`` arguments:
  - Getter function name (``'get_total_energy'``).
  - ``public_name``: attribute name exposed to the user (``code.total_energy``). Defaults to the getter name if omitted.
- The getter's units must be declared in ``define_methods`` or in the ``legacy_function`` / ``remote_function`` signature.

.. code-block:: python

    def define_properties(self, handler):
        """Define read only properties of Tidymess"""
        GravitationalDynamics.define_properties(self, handler)
        handler.add_property('get_total_energy', public_name='total_energy')


Defining the State Model and Particle Sets
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

We must also define how particle sets interact with ``Tidymess``, and the state model of our code.

For a detailed guide on defining the state model, see the :ref:`state model guide<state-model-guide>`.


**State Model**:

The state model is a finite-state machine that tracks the lifecycle of the code (e.g. initialization,
parameter setting, running). AMUSE uses it to enforce that functions are only called in valid states,
and to trigger transitions automatically (e.g. calling ``commit_parameters`` after ``commit_particles``.
The correct call would be ``recommit_parameters``). The state model is defined in ``define_state``.

- Call the parent define_state methods first to inherit the standard states and transitions.
- handler.add_method(state, function_name): function is only callable in state. AMUSE auto-transitions
  to state if the code is in another one, when a valid transition path exists.
- handler.add_transition(from_state, to_state, function_name, is_auto=True):
  - calling ``function_name`` moves the code from ``from_state`` to ``to_state``. ``False`` as the last argument disables the automatic transition, so the user must trigger it explicitly.
- ``self.stopping_conditions.define_state(handler)`` registers the states and methods needed by the stopping conditions functions.


In the example below:
- ``get_spin`` is callable in the ``RUN`` state.
- ``set_spin`` moves the code from ``RUN`` to ``UPDATE``, and is only allowed in ``UPDATE``.
- Transition is non-automatic (``False``). The user must call ``recommit_particles`` (or equivalent) to return to ``RUN``.

.. code-block:: python

    def define_state(self, handler):
        GravitationalDynamics.define_state(self, handler)
        GravityFieldCode.define_state(self, handler)

        handler.add_method('RUN', 'get_spin')
        handler.add_transition('RUN', 'UPDATE', 'set_spin', False)
        handler.add_method('UPDATE', 'set_spin')

        self.stopping_conditions.define_state(handler)


**Particle Sets**:

Particle sets map the low-level per-particle getters and setters onto a ``Particles`` object, so users can do
``code.particles.mass``. Particle sets are defined in ``define_particle_sets``.

- Call the parent ``define_particle_sets`` first. This sets up the default particles set with the
  standard attributes (e.g. mass, position, velocity, radius).
- To expose a custom attribute (e.g. spin), add it with ``handler.add_getter`` / ``handler.add_setter`` on the set name,
  using the same function names declared in ``define_methods``.

.. code-block:: python

    def define_particle_sets(self, handler):
        GravitationalDynamics.define_particle_sets(self, handler)
        handler.add_getter('particles', 'get_spin', names=('wx', 'wy', 'wz'))
        handler.add_setter('particles', 'set_spin', names=('wx', 'wy', 'wz'))
        self.stopping_conditions.define_particle_set(handler)

.. _native-interface-guide:

Defining the native interface
-----------------------------

``interface.cc`` implements every function declared as a ``legacy_function`` or ``remote_function`` in
``TidymessInterface``. AMUSE compiles it, together with TIDYMESS, into the worker executable. The
native interface contains no units, no particle sets and no state logic. It only forwards values to and
from TIDYMESS.

Rules:

- **Names**: the C++ function name must equal the Python function name (``get_dt_const``).
- **Arguments**: the order and number must match the Python declaration, including ``OUT`` arguments.
- **Types**: map the dtype to the C type.

    - ``'i'`` -> ``int``
    - ``'d'`` -> ``double``
    - ``'s'`` -> ``char *``
- **Direction**:

    - ``IN`` arguments are passed by value.
    - ``OUT`` arguments are passed by pointer, and the function must write to them.
- **Return value**: an ``int`` status code. ``0`` is OK, negative values are errors, and AMUSE raises an exception for them.
- **Arrays**: with ``can_handle_array=True``, write the function for a single element. The worker loops over the array.
- **Units**: values arrive already converted to the units declared in the Python interface. Do not convert in C++.
- **Missing functions**: a declared function without a C++ implementation fails at link time.

.. code-block:: cpp

    // argument order matches the addParameter order of new_particle in interface.py.
    int new_particle(
        int *index_of_the_particle,
        double mass,
        double radius,
        double x, double y, double z,
        double vx, double vy, double vz,
        double xi, double kf, double tau,
        double wx, double wy, double wz,
        double a_mb
    ) {
        if (!index_of_the_particle) return -1;
        int id = particle_id_counter++;

        // add the particle to the TIDYMESS state and store its id.
        std::vector<Body>& bodies = tidymess->bodies;
        Body newbody(
            mass, radius, xi, kf, tau, a_mb,
            wx, wy, wz, x, y, z, vx, vy, vz
        );
        newbody.set_id(id);
        bodies.push_back(newbody);

        *index_of_the_particle = id;

        return 0;
    }


Getters and Setters
^^^^^^^^^^^^^^^^^^^

Every particle attribute needs a getter and a setter. The Python declaration decides the
C++ signature through the parameter direction.

.. code-block:: cpp

    int get_mass(int index_of_the_particle, double *mass) {
        if (!mass) return -1;

        int i = get_body_index_by_id(index_of_the_particle);
        if (i < 0) return -1;

        // dereference the pointer with `*`
        // writing ``mass = ...`` only changes the local pointer and the result is lost.
        // this is a common bug.
        *mass = tidymess->bodies[i].m;
        return 0;
    }

    int set_mass(int index_of_the_particle, double mass) {
        int i = get_body_index_by_id(index_of_the_particle);
        if (i < 0) return -1;

        // write directly into the TIDYMESS object
        tidymess->bodies[i].m = mass;
        return 0;
    }


``function.IN`` and ``function.OUT`` in the Python declaration determine how the argument appears in C++.

- ``IN``: data flows from Python to C++.

    - Passed **by value**: ``double mass``, ``int index_of_the_particle``.
    - Read-only from the caller's perspective. Modifying it has no effect outside the function.
- ``OUT``: data flows from C++ to Python.

    - Passed **by pointer**: ``double *mass``.
    - The function must write the result through the pointer: ``*mass = value;``.
    - Without the write, Python receives uninitialized data.
- ``INOUT``: both directions. Passed by pointer. Read the incoming value, then overwrite it.
- Only the status code is returned with ``return``. Every other output goes through an ``OUT`` pointer.


For reference, here are the equivalent python declarations:

.. code-block:: python

    @legacy_function
    def get_mass():
        function = LegacyFunctionSpecification()
        function.addParameter('index_of_the_particle', dtype='i', direction=function.IN)
        function.addParameter('mass', dtype='d', direction=function.OUT)
        function.result_type = 'i'
        function.can_handle_array = True
        return function

    @legacy_function
    def set_mass():
        function = LegacyFunctionSpecification()
        function.addParameter('index_of_the_particle', dtype='i', direction=function.IN)
        function.addParameter('mass', dtype='d', direction=function.IN)
        function.result_type = 'i'
        function.can_handle_array = True
        return function

Building:

- ``include_headers`` in ``TidymessInterface`` lists the headers the generated worker code includes.
  Add any header whose symbols you use.
- Rebuild the worker after every change to ``interface.cc`` **or** to a function signature in
  ``interface.py``. A stale worker is the most common cause of "function not found" and wrong-value errors.
- Return a nonzero code instead of crashing. A segfault kills the worker, and the user only sees a
  generic channel error.


Wrapping Up
~~~~~~~~~~~
Congratulations! You have finished your interface! You can now navigate to the root directory of AMUSE
and install your program.

.. code-block:: bash

    cd amuse/src/
    ./setup install amuse-tidymess


The last thing to add is an import shim in ``src/amuse/community/`` to ensure that your interface
is importable from ``amuse.community.<yourcode>``.

.. code-block:: bash

    cd amuse/src/amuse/community
    mkdir tidymess
    cd tidymess
    touch __init__.py
    touch interface.py


``__init__.py``:

.. code-block:: python

    from amuse.community.tidymess.interface import Tidymess


``interface.py``:

.. code-block:: python

    from amuse.support.import_helper import load_code

    TidymessInterface = load_code('tidymess', 'TidymessInterface')
    Tidymess = load_code('tidymess', 'Tidymess')
