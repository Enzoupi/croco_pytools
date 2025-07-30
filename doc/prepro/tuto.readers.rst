Readers for input data
-----------------------

Several types of data are used to prepare files for CROCO realistic simulations: 

* topographic/bathymetric data to build the model bathymetry
* 3D ocean data (generally from another (re-)analysis) to build the initial and boundary conditions
* Surface atmospheric data to build the atmospheric forcing
* tidal harmonics to build the tidal forcing
* river data to build the river forcing

To read these data, depending on their own formatting, the toolbox uses "readers" that are 
defined in the **Readers** directory. These readers are dictionnaries associating variable names 
from the input data to those used in the toolbox. 

Several readers are already implemented, but you can add any other reader for managing your
input data if needed. 

::

    cd Readers

Four sets of readers exist:

.. list-table::

  * - ``topo_reader.py``
    - Reader for topographic/bathymetric data (e.g. etopo5, etopo2, etopo1, srtm30, 
      homonim, gebco...)
  * - ``ibc_reader.py``
    - Reader for initial and boundary conditions datasets (e.g. mercator, eccov4, 
      soda...)
  * - ``aforc_reader.py``
    - Reader for atmospheric forcing datasets (e.g. era5, cfsr)
  * - ``tides_reader.py``
    - Reader for tides datasets (e.g. tpxo,fes2014)


.. note:: Several readers are designed for "homemade preprocessed data" inherited from **croco_tools** and available in 
          example datasets provided along with CROCO (e.g. etopo2, cfsr, mercator_croco...)


Topography
^^^^^^^^^^

Input data needed by the tools must be in netcdf format. The extensions
of the files could be .nc or .grd.

To build bathymetry from a netcdf file, the dictionnary needs at least four keys:

.. list-table::

  * - ``lon``
    - Longitude 
  * - ``lat``
    - Latitude
  * - ``topo``
    - Name of the 2-D bathymetric field
  * - ``zaxis``
    - Direction of z axis (up or down)


.. warning::

  A supplementary key ``srtm`` needs to be added and set to ``True`` if the input 
  dataset is `STRM30plus <https://topex.ucsd.edu/WWW_html/srtm30_plus.html>`_



Initial and boundary conditions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Reader for initial and boundary conditions (ibc) handles 2D and 3D fields and 
their evolution in time. It requires their coordinates:

.. list-table::

    * - ``depth``
      - Z-coordinates variables 
    * - ``lonr, lonu, lonv``
      - Longitude name for Rho,U,V grid. If only one grid put the same name 
        everywhere
    * - ``latr, latu, latv``
      - Latitude name for Rho,U,V grid. If only one grid put the same name 
        everywhere
    * - ``time, time_dim``
      - Time variable and the associated time dimension

And the following fields:

.. list-table::

    * - ``ssh``
      - Sea Surface Elevation variable name
    * - ``u``
      - Eastward velocity (m/s) variable name
    * - ``v``
      - Northward velocity (m/s) variable name
    * - ``temp``
      - temperature (C) variable name
    * - ``salt``
      - salinity (PSU) variable name

You can also add other tracers if needed following the same pattern::

    'tracer':'tracer_name_in_dataset'

Atmospheric forcing
^^^^^^^^^^^^^^^^^^^

Reader for atmospheric forcing. It handles netcdf and grib formats. 

- The 1st column is the name of the dictionary variables. The allowed variables and their names are defined in the croco_variables.json file.
- The 2nd column is the name of the raw variables.
- The 3rd column is the coefficient needed to convert the variable's unit to the desired unit (see croco_variables.json).
- The 4th column is a flag for accumulated variables. Set it to 'cumul' if applicable and ' ' otherwise.
- If the different variables are in separate files (multi_files = True in make_aforc.py), you need to add how the variables are named to the file names in a 5th colomn


Here is an example for CFSR data, formatted with download scripts inherited from **croco_tools**:

::

     elif data_origin == 'cfsr':
        var_info = [ ['lon'  ,'lon'           ,1.           ,' '      ,' '       ],\
                     ['lat'  ,'lat'           ,1.           ,' '      ,' '       ],\
                     ['tp'   ,'PRATE_L1_Avg_1',1.           ,'cumul'  ,'prate'   ],\
                     ['dswrf','DSWRF_L1_Avg_1',1.           ,'cumul'  ,'dswsfc'  ],\
                     ['uswrf','USWRF_L1_Avg_1',1.           ,'cumul'  ,'uswsfc'  ],\
                     ['t2m'  ,'TMP_L103'      ,cff_temp     ,' '      ,'tmp2m'   ],\
                     ['u10m' ,'U_GRD_L103'    ,1.           ,' '      ,'wnd10m'  ],\
                     ['v10m' ,'V_GRD_L103'    ,1.           ,' '      ,'wnd10m'  ],\
                     ['strd' ,'DLWRF_L1_Avg_1',1.           ,'cumul'  ,'dlwsfc'  ],\
                     ['q'    ,'SPF_H_L103'    ,1.           ,' '      ,'q2m'     ],\
                   ]



Tides
^^^^^

As for ``ibc_reader``, you need to specify the keys for geographical coordinates

.. list-table:: 

   * - ``lonr, lonu, lonv``
     - Longitude name for Rho, U, V grid. If only one grid put the same name 
       everywhere
   * - ``latr, latu, latv``
     - Latitude name for Rho, U, V grid. If only one grid put the same name 
       everywhere

Tide data consist in three fields (elevation, easwtward velocity, northward 
velocity), and each field has two components. Depending on the input dataset, 
those two components can be either Amplitude/Phase or Real/Imaginary part.

If your dataset follows an Amplitude/Phase, keys to declare are:

.. list-table::

   * - ``H_a``
     - Elevation amplitude
   * - ``H_p``
     - Elevation phase
   * - ``U_a``
     - Eastward velocity amplitude
   * - ``U_p``
     - Eastward velocity phase
   * - ``V_a``
     - Northward velocity amplitude
   * - ``V_p``
     -  Northward velocity phase

Or if it follows a Real/Imaginary format, keys to declare are:

.. list-table::

   * - ``H_r``
     - Elevation real part
   * - ``H_i``
     - Elevation imaginary part
   * - ``U_r``
     - Eastward velocity real part
   * - ``U_i``
     - Eastward velocity imaginary part
   * - ``V_r``
     - Northward velocity real part
   * - ``V_i``
     - Northward velocity imaginary part

