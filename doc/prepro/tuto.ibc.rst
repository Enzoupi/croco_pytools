Build initial and boundary conditions
--------------------------------------

Initial and boundary conditions, hereafter "ibc" (surface elevation, 3D currents, barotropic currents, 
temperature and salinity, eventually other tracers) for realistic simulations are extracted 
from an ocean (re-)analysis (generally at lower resolution, and encompassing a larger area), 
named in the following OGCM. 

Initial conditions are interpolated over the whole 3D CROCO grid at the initialization date, 
while boundary conditions are interpolated for the whole simulation timeseries but 
only at the 4 lateral grid boundaries. A sponge layer in CROCO ensures a smooth transition between 
the boundary and the interior values.

These 2 processing steps are performed with ``make_ini.py`` and ``make_bry.py`` scripts. 

The different steps to build ibc are:

* Extrapolate values on mask
* At each Z-level of the OGCM grid, interpolate each field on the CROCO horizontal grid 
* Then, interpolate on the vertical sigma-coordinates
* For velocities (u,v vectors), project them on the grid angle, and shift them to the u,v grid 

User-defined parameters
^^^^^^^^^^^^^^^^^^^^^^^

All the requested user-defined parameters to build the grid are gathered in a configuration file, here named ``ibc.ini``. 

This file contains: 

.. literalinclude:: ../../prepro/ibc.ini
   :language: ini


The **[IBC_Dates]** section defines dates of the simulation:

.. list-table::

   * - ``Yini, Mini, Dini, Hini``
     - year, month, day, hour of the chosen initialization date

The **[IBC_Time_origin]** section defines the time at which the OGCM input data is referenced (e.g. days since XX:XX:XX):

.. list-table::

   * - ``Yorig, Morig, Dorig, Horig``
     - year, month, day, hour of the time origin date


Check the time attribute in your OGCM input file with ncdump -h input_file.
This time origin is used by the scripts to prepare the boundary data (see below). 

.. note:: 

    Origin time and initial time can be different.

The **[IBC_Sigma_params]** section defines the stretching parameters for the sigma coordinate:

.. list-table::

   * - ``theta_s``
     - Vertical sigma-coordinate surface stretching parameter
   * - ``theta_b``
     - Vertical sigma-coordinate bottom stretching parameter
   * - ``N``
     - Number of vertical sigma levels
   * - ``hc``
     - Vertical sigma-coordinate critical depth parameter, giving approximately the transition depth 
        between the horizontal surface levels and the bottom terrain following levels. 

CROCO uses sigma coordinate, which is a generalized vertical terrain-following vertical coordinate system:

.. math::
    :nowrap:

      \begin{eqnarray}
      z(x,y,\sigma,t)  & = & \zeta(x,y,\sigma) +  \left[ \zeta(x,y,t) + h(x,y) \right]  z_0(x,y,\sigma) \\
      z_0 (x,y,\sigma) & = & \frac{ h_c \sigma + h(x,y)Cs(\sigma)}{h_c+h(x,y)}
      \end{eqnarray}


with :

* :math:`z_0 (x,y,\sigma)` a nonlinear vertical transformation
* :math:`\zeta (x,y,\sigma)` the free-surface
* :math:`h(x,y)` the ocean bottom
* :math:`\sigma` afractional vertical stretching coordinate, :math:`-1 \le \sigma \le 0`
* :math:`h_c` a positive thickness controlling the stretching
* :math:`Cs(\sigma)` a nondimensional, monotonic, vertical stretching, :math:`-1 \le (C\sigma) \le 0`, defined as:

.. math::
    :nowrap:

      \begin{eqnarray}
      Cs(\sigma) & = & \frac{e^{\theta_b csf}-1.}{1.-e^{-\theta_b}} \quad \qquad \textrm{if} \ \theta_s  > 0 , \quad  Cs(\sigma)=csf \quad \textrm{otherwise}\\
      csf & = & \frac{1.-cosh(\theta_s  \ sc)}{cosh(\theta_s)-1.}   \quad \textrm{if}    \ \theta_b  > 0 , \quad csf=-sc^2 \quad \textrm{otherwise}\\
      sc  & = & \frac{\sigma-N}{N}  \\
      \end{eqnarray}


.. warning:: vertical grid stretching parameters MUST be the same here in the preprocessing, and in ``croco.in``!

The **[IBC_Options]** section defines several parameters regarding the initial input data:

.. list-table::

   * - ``input_reader`` 
     - keyword of the reader to use as defined in ``readers.jsonc`` 
   * - ``tndx`` 
     - time index to read in the input dataset if the input file contains several time steps
   * - ``Nzgoodmin`` 
     - minimum number of valid data in a given z-level layer to consider this z-level as valid.
       If at a certain depth this threshold is not reached, the level will be considered as not intersecting the ocean.
   * - ``tracers`` 
     - list of tracers to consider. Names defined here must also be defined in your reader
   * - ``conserv`` 
     - 0/1 flag to correct the 3D velocities according to the barotropic OGCM transport,
       i.e. for each water column remove the integrated tranport on the sigma grid and add instead the OGCM transport: 
       ``u(z) = u(z) - integ(u.ds) + integ(u_ogcm.dz)`` 
   * - ``obc_dict``
     - define boundary status: opened or closed (1=open , [S W E N])
   * - ``cycle_bry``
     - used if you want to create a cycle in number of days on bry conditions: typically, to have a repetition 
       of a year of boundary forcing ``cycle`` would be set to 365. If no cycling put 0.

.. note::

    Initialization time for the simulation is set by Yini, Mini, Dini, Hini. Time in the input file is not considered 
    for creating the initial file, only the time index, tndx, to select data in the input file is considered. 


The **[IBC_Files]** section defines directories and path of inputs and outputs files:

.. list-table::

   * - ``input_dir`` 
     - path of OGCM input data
   * - ``ini_prefix`` 
     - prefix of OGCM input data filenames (expected filename form is ``prefixY????M??input_extension``)
   * - ``bry_prefix`` 
     - prefix of OGCM input data filenames. In bry case , several days/months need to be given. To facilitate input 
       selection we use python `glob module <https://docs.python.org/3/library/glob.html>`_ 
       which finds all the pathnames matching a specified pattern according to the 
       rules used by the Unix shell. In ``input_prefix``, select a specified pattern and use Unix shell rules (\*, \$) 
       to select all files following it. 
   * - ``input_extension`` 
     - extension (e.g. .nc or .cdf) of OGCM input data filenames (expected filename form is ``prefixY????M??input_extension``)
   * - ``multi_files`` 
     - True/False flag to indicate if the different variables are in separated files or in the same input file
   * - ``input_file_ssh, input_file_temp, input_file_salt, input_file_u, input_file_v`` 
     - if ``multi_files`` is True provide the names of variables in the various filenames 
       (expected filenames form is ``prefixinput_file_var.Y????M??input_extension``)
   * - ``ini_file``
     - Path/name of the CROCO initial file that will be created
   * - ``bry_file``
     - Path/name of the CROCO boundary file that will be created
   * - ``bry_file_format``
     - how boundary files are splitted (options: MONTHLY,YEARLY,FULL)
   * - ``grd_file``
     -  Path/name of the CROCO grid file

In the provided example of ``ibc.ini``, we use as initial and boundary 
conditions the 
`Mercator product GLORYS12 <https://data.marine.copernicus.eu/product/GLOBAL_MULTIYEAR_PHY_001_030/description>`_, 
but already processed in a CROCO-like format by tools available for 
downloading Mercator data in croco_tools.  
An extraction from January 2013 to March 2013 is available in the tutorial 
section of CROCO website: https://www.croco-ocean.org/trainings/, in the 
section 'Regional configuration (#define REGIONAL in cppdefs.h)' 
under 'Global datasets needed for preprocessing'. Here is the link to 
download them: https://data-croco.ifremer.fr/CONFIGS_EXAMPLES/DATASETS_GLOB_INTER/CROCO/MERCATOR_GLOB_201301.tar.gz
The following 3 files are provided:

* ``mercator_Y2013M1.cdf``
* ``mercator_Y2013M2.cdf``
* ``mercator_Y2013M3.cdf``

These files are not "original" mercator files, and we will use the 
``mercator_croco`` keyword in ``readers.jsonc`` to differentiate their formatting. 


Check or add reader for input data
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Check/edit the reader configuration, ``readers.jsonc``, for these data. 
In this example, we use the ``mercator_croco`` style of formatting:

.. code-block:: json

   "mercator_croco": {
        "depth": "depth",
        "lonr": "lonT",
        "lonu": "lonU",
        "lonv": "lonV",
        "latr": "latT",
        "latu": "latU",
        "latv": "latV",
        "ssh": "ssh",
        "temp": "temp",
        "salt": "salt",
        "u": "u",
        "v": "v",
        "time": "time",
        "time_dim": "time"
      }

You can check the variables name from the input data by doing:

::

  ncdump -h mercator_Y2013M1.cdf

If you have downloaded mercator data on your own, with a more "mercator-native" 
format, you may rather use the ``mercator`` dictionnary:

.. code-block:: json

   "mercator": {
        "depth": "depth",
        "lonr": "longitude",
        "lonu": "longitude",
        "lonv": "longitude",
        "latr": "latitude",
        "latu": "latitude",
        "latv": "latitude",
        "ssh": "zos",
        "temp": "thetao",
        "salt": "so",
        "u": "uo",
        "v": "vo",
        "time": "time",
        "time_dim": "time"
      },


If you have another type of input data, not already existing in reader 
configuration (``readers.jsonc``), you can add it. 

Build the initial conditions with ``make_ini.py``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* Edit the ``ibc.ini`` configuration file. 
* Eventually edit the ``readers.jsonc`` reader dictionnary
* Launch the script:

  ::

    ./make_ini.py ibc.ini

* Check the generated file, which path/name is defined as ``ini_file`` 
  in ``ibc.ini``. In this example it will be: 

``croco_ini_mercator_croco_Y2013M01.nc``

Build the boundary conditions with ``make_bry.py``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``make_bry`` is quite similar to ``make_ini``, but you will have serveral time 
frames in the output bry file, and only the four boundaries are computed 
instead of the full 3D grid. 

As for ``make_ini``, edit ``ibc.ini``, and launch:

::

  ./make_bry.py ibc.ini

Check the generated files, which path/name is defined as ``ini_file`` in ``ibc.ini``. 
In this example they will be: 

```
croco_bry_mercator_croco_Y2013M01.nc
croco_bry_mercator_croco_Y2013M02.nc
croco_bry_mercator_croco_Y2013M03.nc
```

