Build CROCO initial and boundary conditions
--------------------------------------------

This section presents the use of ``make_aforc.py``
to create atmospheric forcing for
realistic regional configurations with CROCO. 

The different steps to build atmospheric forcing are:

#. Select area of interest
#. Format metadata
#. Save data by variable on a daily or monthly files

Fill the Reader
^^^^^^^^^^^^^^^

In this tutorial, we will use as amtospheric data the 
`ERA5 Reanalysis (single levels) product <https://cds.climate.copernicus.eu/datasets/reanalysis-era5-single-levels?tab=overview>`_.

You can check the variables name from these input data by doing:
::

  ncdump -h filename.nc

You thus, first need to check/edit the atmospheric reader, ``Readers/aforc_reader.py``, for these data. 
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

* The 1st column is the name of the dictionary variables. The allowed variables and their names are defined in the croco_variables.json file.

* The 2nd column is the name of the raw variables.

* The 3rd column is the coefficient needed to convert the variable's unit to the desired unit (see croco_variables.json).

* The 4th column is a flag for accumulated variables. Set it to 'cumul' if applicable and ' ' otherwise. 

* If the different variables are in separate files (multi_files = True in make_aforc.py), you need to add how the variables are named to the file names in a 5th colomn: 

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

 
Using make_aforc
^^^^^^^^^^^^^^^^

Before running ``make_aforc.y``, **USER OPTIONS** section needs to be filled. 
There are several parts in it:


* **INPUT**:

::

  data_origin = 'era_ecmwf'
  input_dir = '/path/in/'
  input_prefix = 'era_5-copernicus__*'
  long_conv_reana = '360'
  multi_files = False 

``data_origin`` is the input data dictionary as defined in the Readers/aforc_reader.py.

``input_dir`` is the data path. When input_dir = /path/in/, here are the path possibilities:

* your data can be entered directly, (final_pathin = '/path/in/')

* there can be one folder per year with:

  * all the year's data in this folder (final_pathin = '/path/in/YYYY/')

  * data placed in monthly sub-folders (final_pathin = '/path/in/YYYY/MM/')

* monthly folders (final_pathin = '/path/in/MM/')

``input_prefix`` for multifiles, if the name of the file begin with the variable name, write '*' before sufix.

.. note::

    Input data can be netcdf files or grib files.

``long_conv_reana`` is the longitude convention of the atmospheric data : '360' if [0, 360]° ; '180' if [-180, 180]°.

``multi_files`` if one file per variable in input, set True.

* **OUTPUT**:

::

  output_dir = '/path/out/'
  output_file_format = "MONTHLY"

``output_file_format`` How output files will be split (MONTHLY,DAILY). Output files will be netcdf files.


* **Grid size**:

::

  ownArea = 0 # 0 if area from croco_grd.nc
              # 1 if own area
  if ownArea == 0:
      croco_grd = '/pathin/to/your/croco/grid/croco_grd.nc'
  else:
      lon_min,lon_max,lat_min,lat_max = 4,27,-40,-24

  long_conv_grd = '360'

If the extent of atmospheric data allows, a margin of 4 indices is taken on each side. Otherwise, as much as possible.

``long_conv_grd`` is the longitude convention of the croco grid : '360' if [0, 360]° ; '180' if [-180, 180]°. The script will align the atmospheric data convention with that of the grid.

* **Dates limits**:

::

  Yorig = 1950                 # year defining the origin of time as: days since Yorig-01-01
  Ystart, Mstart = 1980,1   # Starting month
  Yend, Mend  = 1980,1  # Ending month

.. note:: 

    Origin time and initial time can be different.

* **Options**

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
  if extrapolation_sst:
      data_with_mask = 'sst'
      sst_interp = 'nearest'

``extrapolation_sst`` is used when there is no STRD variable in raw data. STRD will be calculated with STR and SST. SST may or may not be extrapolated to the coast. If it is not, this may result in temperature spike at the coast at certain points. However, note that extrapolation increases pre-processing time. If STRD is in raw data, extrapolation_sst will no be considered. If your variable is not the sea surface temperature but the surface temperature, no need to set True.

``data_with_mask`` is the name of the variable that contains the land mask (usually the 'sst' variable).

``sst_interp`` is the interpolation method: it can be either nearest neighbors or the Clough-Tocher cubic method. It is strongly recommended to use the nearest neighbors method because data extrapolation should depend on the nearest area.

::

  drowning = False
  if drowning:
      data_with_mask = 'sst'
      drowning_interp = 'nearest'
      drowning_plot = True
      if drowning_plot:
          drowning_plot_folder = output_dir

``drowning`` enables data extrapolation from the ocean mask to the land mask for all variables.
 
``data_with_mask`` is the name of the variable (from the dictionary in aforc_reader.py) that contains the land mask (usually the 'sst' variable).

``drowning_interp`` is the interpolation method: it can be either nearest neighbors or the Clough-Tocher cubic method. It is strongly recommended to use the nearest neighbors method because data extrapolation should depend on the nearest area.

``drowning_plot`` enables the creation of a figure to represent the data before and after extrapolation to visualize the differences. 

``drowning_plot_folder`` is the output path for the figures.
 

To use ``make_aforc.py``, activate your conda environment and do:
::

  python make_aforc.py


Using the files with CROCO
^^^^^^^^^^^^^^^^^^^^^^^^^^

To use these formatted atmospheric files as input for the CROCO model, the CPP keys ONLINE, FORMATTED, and BULK_LW must be enabled.


