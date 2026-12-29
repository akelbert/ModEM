.. _modem-namelist:

ModEM Namelist - Additional Settings
=====================================

ModEM now has a Fortran Namelist which can be used to supply ModEM with runtime
options. So far, this name list is completely optional; however, it may provide
some features which are convenient and useful.

A Fortran namelist is a file that can provide input for Fortran executables.
The ModEM namelist must be named ``namelist.modem.nl`` and must be present in
the same directory as you run the ModEM executable.

A copy of the ModEM namelist is listed below, but you can also use a ModEM
executable by using the ``-N`` command line argument:

.. code-block:: bash

    $ ./Mod3DMT_SP2 -N

This will create a file named ``namelist.modem.nl`` in the current directory.
If this file already exists, ModEM will *not* create this file.

Each namelist section is optional and can be omitted completely if desired.

.. code-block:: text
   :caption: Example ModEM Namelist file

    &settings
        ! 'output_level' below overrides -V passed in on the command line
        output_level = 'regular'
        ! Covariance Type: 'AR' (default),  'H2' (Bi-Helmholtz) 
        ! Currently performs no actions - use Inv control file or command line arg
        covariance_type = 'AR'
    /
    &io
         data_input_format = 'ASCII'
         data_output_format = 'ASCII'
         model_input_format = 'WS'
         model_output_format = 'WS'
         efield_input_format = 'binary'
         efield_output_format = 'binary'
     /
     &forward
         esoln_output = 'ALL'
         surface_output = .false.
     /
     &forward_mt
         ! spherical build; the Cartesian build writes SFF = .false. here
         preset = 'spherical_mt'
     /
     &forward_tide
         SFF = .false.
     /


.. |br| raw:: html

   <br />


Namelist Options Reference
-----------------------------

settings Section
~~~~~~~~~~~~~~~~~

.. table :: &settings namelist options 
    :widths: 15 15 7 30

    +-----------------+-----------------------------+-----------+---------------------------------------------+
    | Name            | Values                      | Default   | Description                                 |
    +=================+=============================+===========+=============================================+
    | output_level    | 'debug', 'full', 'regular', | 'regular' | Indicates the desire level of output level  |
    |                 | 'compact', 'result', 'none' |           | to the screen and to files.                 |
    |                 |                             |           | Note: This value will override -v passed on |
    |                 |                             |           | the command line.                           |
    +-----------------+-----------------------------+-----------+---------------------------------------------+
    | covariance_type | 'AR', 'H2'                  | 'AR'      | Covariance type for inversion.              |
    |                 |                             |           | Currently has no effect, see note below.    |
    +-----------------+-----------------------------+-----------+---------------------------------------------+


.. note::

   The `covariance_type` Namelist option currently has no effect. To set it,
   use the 'Covariance backend CovType' option in the inversion control file.
   Additional reference on the covariance type can be found at:
   :ref:`h2-covariance-type`.


forward Sections
~~~~~~~~~~~~~~~~

The forward computation is configured per transmitter type. ``&forward``
applies to every transmitter type in the run; ``&forward_mt``,
``&forward_csem``, ``&forward_tide``, ``&forward_global`` and
``&forward_sff`` apply to one type each. The configuration keys below can be
set in ``&forward`` or in the type groups, but not in both in one file.
``esoln_output`` and ``surface_output`` are ``&forward`` keys only.

Nothing is assumed from a missing group:

* MT transmitters get ``preset = 'spherical_mt'`` in the spherical build, in
  the jobs that run forward solves (``-F``, ``-I``, ``-J``, ``-M``, ``-T``,
  ``-x``, ``-g``, ``-A``, ``-S``), without nested, RHS or E0 boundary files.
  Otherwise MT transmitters keep the quasi-1D boundary conditions. In an
  inversion the primary is computed once, from the prior model, and stays
  fixed.
* CSEM, TIDE and GLOBAL transmitters keep their own source.
* SFF transmitters need a group.
* An ``-E`` run takes its primary from the command line, and the keys below
  are an error there.

Every run prints the configuration of each transmitter type, with where each
value came from, and writes it to ``namelist.resolved.nl``. Used as
``namelist.modem.nl``, that file reproduces the run.

.. table :: &forward and &forward_<type> namelist options
    :widths: 15 15 7 30

    +-----------------------+-------------------+-----------+---------------------------------------------------------------+
    | Name                  | Values            | Default   | Description                                                   |
    +=======================+===================+===========+===============================================================+
    | SFF                   | .true., .false.   | (none)    | The secondary field formulation, on or off. Must be set in a  |
    |                       |                   |           | group that sets any other key, unless the group sets a preset.|
    +-----------------------+-------------------+-----------+---------------------------------------------------------------+
    | preset                | 'spherical_mt',   | 'none'    | 'spherical_mt': SFF on, primary_model = 'average',            |
    |                       | 'none'            |           | primary_field = 'compute', the MT plane-wave source,          |
    |                       |                   |           | primary_normalization = 'auto'. Keys set next to it override  |
    |                       |                   |           | it. Only in &forward_mt (or &forward with MT data only), and  |
    |                       |                   |           | only in the spherical build.                                  |
    +-----------------------+-------------------+-----------+---------------------------------------------------------------+
    | primary_model         | 'file', 'average' | (none)    | The 1D model of the primary. 'file': primary_model_file.      |
    |                       |                   |           | 'average': the 3D model, per earth layer, the median over the |
    |                       |                   |           | side cells (&primary1d average_rule = 'volume': volume mean). |
    +-----------------------+-------------------+-----------+---------------------------------------------------------------+
    | primary_model_file    | path              | (none)    | The 1D model (a laterally uniform .rho on the grid, or a      |
    |                       |                   |           | global1d layered .prm), when primary_model = 'file'.          |
    +-----------------------+-------------------+-----------+---------------------------------------------------------------+
    | primary_field         | 'file', 'compute' | (none)    | The primary E-field. 'file': primary_field_file. 'compute':   |
    |                       |                   |           | computed internally (spherical build only).                   |
    +-----------------------+-------------------+-----------+---------------------------------------------------------------+
    | primary_field_file    | path              | (none)    | The primary E-field (.esoln), when primary_field = 'file'.    |
    +-----------------------+-------------------+-----------+---------------------------------------------------------------+
    | primary_source_file   | path              | (none)    | A spherical-harmonic source (.prm) for a computed primary,    |
    |                       |                   |           | used unmodified. Required for non-MT types. Without it, MT    |
    |                       |                   |           | uses the plane-wave source rotated to the model region.       |
    +-----------------------+-------------------+-----------+---------------------------------------------------------------+
    | primary_normalization | 'auto', 'modem',  | 'auto'    | Scale of a computed primary; the data do not depend on it.    |
    |                       | 'none', 'surface' |           | 'modem': E = 1 at the top of the air, the Cartesian code's    |
    |                       |                   |           | convention, so it depends on the air thickness. 'surface':    |
    |                       |                   |           | each mode's dominant horizontal E = 1 at the surface at the   |
    |                       |                   |           | region centre, for any air layers. 'none': as the source      |
    |                       |                   |           | defines it. 'auto': 'modem' for the MT plane-wave source,     |
    |                       |                   |           | 'none' for a source file. The spherical surface field differs |
    |                       |                   |           | from the Cartesian one by design: see testing/SFF/README.md.  |
    +-----------------------+-------------------+-----------+---------------------------------------------------------------+
    | esoln_output          | 'ALL',            | 'ALL'     | EM solution output granularity (&forward only).               |
    |                       | 'PER_PERIOD',     |           | 'ALL': Write all esolns output into one file.                 |
    |                       | 'PER_PERIOD_MODE',|           | 'PER_PERIOD': Write esolns output into a file for each period |
    |                       | 'NONE'            |           | 'PER_PERIOD_MODE': Write esolns into a file for each period   |
    |                       |                   |           | and mode.                                                     |
    |                       |                   |           | 'NONE': Write no EM solution file (the primary's own file,    |
    |                       |                   |           | primary_output = 'modem', is still written, whole).           |
    +-----------------------+-------------------+-----------+---------------------------------------------------------------+
    | surface_output        | .true., .false.   | .false.   | Also write the E and H fields at the Earth's surface          |
    |                       |                   |           | (&forward only; spherical build): one ASCII file per period   |
    |                       |                   |           | and mode, <stem>.T<ii>.mode<mm>.surface, where <stem> is the  |
    |                       |                   |           | EM solution file name (else the data file name) without its   |
    |                       |                   |           | extension. The 14 columns of primary_surface_output (lat,     |
    |                       |                   |           | lon, then Hr, Hth, Hph, Er, Eth, Eph, real and imaginary) at  |
    |                       |                   |           | the surface cell centres, by the interpolation of the field   |
    |                       |                   |           | data: E and Hr at z = 0 exact to the grid, Hth and Hph from   |
    |                       |                   |           | the faces half a cell above and below, Er on the Earth side.  |
    |                       |                   |           | See 3D_MT/SurfaceOutput.f90.                                  |
    +-----------------------+-------------------+-----------+---------------------------------------------------------------+

io Section
~~~~~~~~~~~

.. table :: &io namelist options 
    :widths: 15 15 7 30

    +------------------------+-----------------------------+-----------+----------------------------------------------------+
    | Name                   | Values                      | Default   | Description                                        |
    +========================+=============================+===========+====================================================+
    | data_input_format      | 'ASCII', 'HDF5'             | 'ASCII'   | Input format for data                              |
    +------------------------+-----------------------------+-----------+----------------------------------------------------+
    | data_output_format     | Same as data_input_format   | 'ASCII'   | Output format for data                             |
    +------------------------+-----------------------------+-----------+----------------------------------------------------+
    | model_input_format     | 'WS', 'HDF5', 'binary',     | 'WS'      | Input format for the model.                        |
    |                        |                             |           | 'WS': ModEM version of Weerachai Siripunvaraporn’s.|
    |                        |                             |           | WSINV3DMT model version.                           |
    |                        |                             |           | 'HDF5': Only available if ModEM                    |
    |                        |                             |           | is built with HDF5.                                |
    |                        |                             |           | 'binary': Fortran Binary Format.                   |
    |                        |                             |           | 'RM': Based on Randall Mackie                      |
    |                        |                             |           | model format.                                      |
    +------------------------+-----------------------------+-----------+----------------------------------------------------+
    | model_output_format    | Same as model_input_format  | 'WS'      | Output format for the model.                       |
    |                        |                             |           | Same options as model_input_format                 |
    +------------------------+-----------------------------+-----------+----------------------------------------------------+
    | efield_input_format    | 'binary', 'HDF5', 'ASCII'   | 'binary'  | Input file format for electric field               |
    +------------------------+-----------------------------+-----------+----------------------------------------------------+
    | efield_output_format   | Same as efield_input_format | 'binary'  | Output file format for electric field              |
    +------------------------+-----------------------------+-----------+----------------------------------------------------+
    | jacobian_output_format | 'binary', 'ASCII'           | 'binary'  | Output file format for the Jacobian                |
    +------------------------+-----------------------------+-----------+----------------------------------------------------+

Removed: spherical_mt Section
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The ``&spherical_mt`` section (``fake_grid``, ``fake_center_latlon``,
``fake_data_orientation``) has been removed. Its options were never used:
ModEM does not rotate or recentre the model grid, and does not reorient the
data. For the secondary field formulation in spherical coordinates, the
source of the 1D primary field is rotated to the model region instead. A
namelist file that still contains ``&spherical_mt`` is accepted; the section
is ignored, with a warning.
