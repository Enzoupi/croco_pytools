Build CROCO atmospheric forcings
================================

This section presents the use of ``make_aforc.py``
to create atmospheric forcing for
realistic regional configurations with CROCO. This script is linked with the namelist ``namelist_aforc.ini`` where all the user's choices are written. The other important script that will permit to access data is the reader ``aforc_reader.py``. 

The different steps to build atmospheric forcings are:

#. Select area of interest
#. Format metadata
#. Save data by variable on a daily or monthly files

Atmospheric Data - NetCDF or GRIBB
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

First of all, you need to have atmospheric data (you can download the `ERA5 Reanalysis (single levels) product <https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels?tab=overview>`_, that will be used for this tutorial).
The data can be GRIBB Files or NetCDF Files.

If your atmospheric data are NetCDF files, you can access the metadata by doing:
::

  ncdump -h filename.nc

Atmospheric metadata : aforc_reader.py
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

To access the atmospheric data, informations like the variables' name or the units have to be written in the reader ``aforc_reader.py`` in the ``Readers`` folder.

Here we use the ``era_ecmwf`` style of formatting:

::

    elif data_origin == 'era_ecmwf':
        var_info = [ ['lon'  ,'longitude'     ,1.           ,' '      ],\
                     ['lat'  ,'latitude'      ,1.           ,' '      ],\
                     ['tp'   ,'tp'            ,cff_tp       ,'cumul'  ],\
                     ['ssr'  ,'ssr'           ,cff_heat     ,'cumul'  ],\
                     ['t2m'  ,'t2m'           ,cff_temp     ,' '      ],\
                     ['u10m' ,'u10'           ,1.           ,' '      ],\
                     ['v10m' ,'v10'           ,1.           ,' '      ],\
                     ['strd' ,'strd'          ,cff_heat     ,' '      ],\
                   ]

* The 1st column is the name of the dictionary variables. The allowed variables and their names are defined in the ``Readers/croco_variables.json`` file.

.. warning::

    To run, CROCO needs : tp (total precipitation), ssr (surface net solar radiation), t2m (2m temperature), u10m(10m u-component of wind), v10m (10m v-component of wind), strd (surface thermal radioation downwards), r (relative humidity).
 
    Preprocessing allow to give uswrf (upward short wave radiation flux surface) and dswrf (downward short wave radiation flux surface) insead of ssr (will calculate it).

    Preprocessing allow to give str (surface net thermal radiation) and sst (sea surface temperature) insead of strd (will calculate it).

    Preprocessing allow to give q (specific humidity) insead of r (will calculate it).

    The msl (mean sea level pressure) variable is optional.

* The 2nd column is the name of the raw variables present in your atmospheric file.

* The 3rd column is the unit conversion coefficient to convert the netcdf variable’s unit into the one required by CROCO.

.. note::

  The wanted units are specified in ``Readers/croco_variables.json``. If the unit is already correct, set it to 1. Some coefficients have already been calculated to assist the user, these are the variables cff_*. For temperature, the value is not used as a coefficient but rather as data-cff_temp.

* The 4th column is a flag for accumulated variables (instead of instantaneous variables). Set it to 'cumul' if applicable and ' ' otherwise. 

* The 5th column exists only for data where each variable is written in a separate file. Below is an example where the data is in multi-files. It is necessary to specify the part of the filename that is specific to each variable. 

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

User choices : namelist_aforc.ini
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The namelist ``namelist_aforc.ini`` will provide to ``make_aforc.py`` the informations of input/output, grid size, date computation and different options.

The namelist is composed by several parts :

Inputs
^^^^^^

::

  data_origin = era_ecmwf
  input_dir = /path/inputs/
  input_prefix = era_5-copernicus__*
  long_conv_reana = 360
  multi_files = False 

``data_origin`` is the input data dictionary as defined in the Readers/aforc_reader.py.

``input_dir`` is the atmospheric data path. When input_dir = /path/in/, here are the path possibilities:

* your data can be entered directly, (final_pathin = '/path/in/')

* there can be one folder per year with:

  * all the year's data in this folder (final_pathin = '/path/in/YYYY/')

  * data placed in monthly sub-folders (final_pathin = '/path/in/YYYY/MM/')

* monthly folders (final_pathin = '/path/in/MM/')

.. note::

    ``ìnput_dir`` must end with '/'.


``input_prefix`` is the prefix of the file names. As its name indicates, the prefix must be placed before the date. For multi-files, if the name of the file begin with the variable name, write '*' before the prefix.

For example, the prefix can be **era5_*** or ***_era5_*** if multi-files.

``long_conv_reana`` is the longitude convention of the atmospheric data : '360' if [0, 360]° ; '180' if [-180, 180]°.

``multi_files``
If all variables are in the same file: False
If each variable is written in its own files: True
If True, specify the variable names in the 5th column of Readers/aforc_reader.py.

Outputs
^^^^^^^

::

  output_dir = /path/out/
  output_file_format = MONTHLY

``output_dir`` is the output path processed atmospheric data.

.. note::

    ``output_dir`` must end with '/'.

``output_file_format`` is how output files will be split (MONTHLY,DAILY). Output files will be netcdf files.


Grid
^^^^

::

  ownArea = 0
  croco_grd = /path/to/croco_grd.nc
  lon_min = 4
  lon_max = 27
  lat_min = -40
  lat_max = -24

  long_conv_grd = 360

``ownArea`` will take '0' is the area is defined from a croco_grd.nc and '1' if the area depend of the extend below.

``croco_grd`` is the path and the name of the croco grid.

``lon_min``, ``lon_max``, ``lat_min``, ``lat_max`` are the extend of the area wanted if ``ownArea`` is equal to 1.

``long_conv_grd`` is the longitude convention of the croco grid or the extend : '360' if [0, 360]° ; '180' if [-180, 180]°. The script will align the atmospheric data convention with this convention.

.. note::

  If the extent of atmospheric data allows, a margin of 4 indices is taken on each side. Otherwise, as much as possible.

Date computation
^^^^^^^^^^^^^^^^

::

  Yorig = 1950             
  Ystart = 1980
  Mstart = 1
  Yend = 1980
  Mend  = 2 

``Yorig`` is the year that will define the origin of time as : 'days since ``Yorig``-01-01'.

.. warning:: 

    The origin year have to be the same than croco_bry.nc and croco_ini.nc

``Ystart``, ``Mstart``, ``Yend``, ``Mend`` are the start and end years and months.

Options
^^^^^^^

::

  interp_crocogrd = True
  bulk_lw = False

``interp_crocogrd`` is to interpolate atmospheric data on the croco grid, this will create the croco_blk.nc. If False, this will create formatted data to be used with CROCO's online interpolation. 

.. note::

  If True, ``output_file_format`` will be automatically MONTHLY.

``bulk_lw`` is linked with CROCO CPP-KEY BULK_LW. 

If bulk_lw = True  <=> define BULK_LW CPP KEY : if STR given return STRD

If bulk_lw = False <=> undef  BULK_LW CPP KEY : if STR given return STR

.. note::

  Whatever bulk_lw, if STRD is given, return STRD (<=> define BULK_LW CPP KEY)).

::

  cumul_step = 1

``cumul_step`` is the data accumulation time in hours. This variable is used with the 4th column of the dictionary in the Readers/aforc_reader.py script. If the variable is flagged 'cumul', the data will be decumulated. 

.. warning::

    For unit conversion (the 3rd column of the dictionary from aforc_reader.py), the user doesn't need to worry about the number of hours when converting units. Division by the number of hours is handled by the script.
    
    For example, if the precipitation is cumulative and unit is kg.m-2 (cumul for a given x hours). The user must indicate the coefficient in aforc_reader.py to convert the unit of the data into cm/day. This coefficient helps the code to convert the data correctly and does not depend on the cumul duration: it's only about unitary units. In this case, the coefficient is cff_tp3 (cf aforc_reader.py), which divides by 3600 to go from kg.m-2 for x hours into kg.m-2 for xx seconds, and multiplies by 8640 to transform kg.m-2.s-1 into cm/day but the user doesn't have to take the x hours into account.

::

  READ_PATM = False

``READ_PATM`` to convert the atmospheric pressure, set True.

::

  extrapolation_sst = True

``extrapolation_sst`` is used when there is no STRD variable in raw data. STRD will be calculated with STR and SST. SST may or may not be extrapolated to the coast. If it is not, this may result in temperature spike at the coast at certain points. However, note that extrapolation increases pre-processing time. If STRD is in raw data, extrapolation_sst will no be considered. If your variable is not the sea surface temperature but the surface temperature, no need to set True.

::

  drowning = False
  data_with_mask = sst
  drowning_plot = True
  drowning_plot_folder = output_dir

``drowning`` enables data extrapolation from the ocean mask (of the atmospheric data) to the land mask (of the atmospheric data) for all variables. This step prevents unsuitable land values from being used to force a higher-resolution ocean model, thereby reducing biases in sensitive variables such as coastal temperature.
 
``data_with_mask`` is the name of the variable (from the dictionary in aforc_reader.py) that contains the land mask (usually the SST variable).

``drowning_plot`` enables the creation of a figure to represent the data before and after extrapolation to visualize the differences. 

``drowning_plot_folder`` is the output path for the figures.
 
Run preprocessing script
~~~~~~~~~~~~~~~~~~~~~~~~

To run ``make_aforc.py``, activate your conda environment ``croco_pyenv`` and launch:

::

  python make_aforc.py namelist_aforc.ini

CROCO Runs
~~~~~~~~~~

To resume, two kind of outputs can be create : 

* Formatted data (``interp_crocogrd`` = False)

* croco_blk.nc   (``interp_crocogrd`` = True)

Formatted data
^^^^^^^^^^^^^^

To use these formatted atmospheric files as input for the CROCO model, the CPP keys ``BULK_FLUX``, ``ONLINE``, ``FORMATTED``, and ``BULK_LW`` must be enabled.

croco_blk.nc
^^^^^^^^^^^^

To use croco_blk.nc, the CPP key ``BULK_FLUX`` has to be enabled.

If ``bulk_lw`` was activated, CPP key ``BULK_LW`` has to be enabled.

