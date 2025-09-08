Download some datasets
----------------------

.. note::

  Python API used here are included in conda environnement ``croco_pyenv``


.. note:: 

    These scripts are compatible with a croco grid passing through antimeridien.



Download Glorys dataset
^^^^^^^^^^^^^^^^^^^^^^^

``download_glorys_data_copernicus_cli.py`` allows to download dataset from 
CMEMS website using the new Copernicus Marine API. Further informations on the 
API is given here:
https://help.marine.copernicus.eu/en/articles/7949409-copernicus-marine-toolbox-introduction

A CMEMS account is needed in order to retreive the data. Your login and 
password are asked each time you want to use this script. 

This script takes advantage of "subset" function of copernicusmarine API which 
allows to download a subset of the original files.

.. warning::

  When using ``subset`` functionnality, dataset is converted to Analysis-Ready 
  Cloud-Optimized (ARCO) format. Data are the same, except for time variable 
  where date is centered at midnight instead of noon for original files. For 
  more intel on the difference between netcdf and ARCO format go to this 
  `page <https://help.marine.copernicus.eu/en/articles/8656000-differences-between-netcdf-and-arco-formats>`_

  To use ``download_glorys_data_copernicus_cli.py``, **USER CHANGES** section 
  needs to be filled

* **Dates**:
  ::

    Ystart,Mstart = 2013,1 # Starting month
    Yend,Mend = 2013,3    # Ending month 

Representing the starting and ending month of you simulation

* **Product informations**:
  ::

    product_id = 'cmems_mod_glo_phy_my_0.083deg_P1M-m'
    variables = ["zos","uo","vo","thetao","so"]
    multi_files = False

The desired product type is specified with ``product_id`` along the variables you 
want to download. In case of large dataset, ``multi_files`` option allows to 
put each variable in its own netcdf.

List of all the product is available on `Copernicus website <https://data.marine.copernicus.eu/products>`_  
but here a list of common used datasets:

.. list-table::

  * - Dai9ly Reanalysis
    - ``cmems_mod_glo_phy_my_0.083deg_P1D-m``
  * - Monthly Reanalysis
    - ``cmems_mod_glo_phy_my_0.083deg_P1M-m``
  * - Daily Analysis and Forecast 
    - ``cmems_mod_glo_phy_anfc_0.083deg_P1D-m``

* **CROCO informations**:
  ::

    croco_dir = '../'
    grd_file = 'croco_grd.nc'

* **Output informations**:
  ::

    output_dir = './GLORYS_DATA/'
    output_prefix = 'glo12-reana-daily'

After completing all fields, lauch the script::

    python doawnload_glorys_data_copernicus_cli.py

Login and password will be asked and data downloaded on put inside ``output_dir``.


Download atmospheric forcing from ERA5
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``download_era5.py`` makes possible to download data for atmospheric forcing
from ECMWF ERA5 reanalysis datasets from the Climate 
Data Store (CDS) of Copernicus https://cds.climate.copernicus.eu
    
This script use the `CDS API <https://ewds.climate.copernicus.eu/how-to-api>`_ 
to connect and download specific ERA5 variables, for a chosen area and monthly date 
interval, required by CROCO to perform simulations with atmospheric forcing. 

Furthermore, this script use ERA5 parameter names and not 
parameter IDs as these did not result in stable downloads.

This script perform also some reformating of the native file to be able 
to use directly those files with CROCO.

Note that native ERA5 file are keeped with _native.nc suffix.


.. note:: 

    Follow instructions on `CDS API <https://ewds.climate.copernicus.eu/how-to-api>`_ 
    to create the file ``$HOME/.cdsapirc`` This file should contains your login and 
    key informations like this :

    ::

      url: https://cds.climate.copernicus.eu/api
      key: ***your key value***



Help on usage and details on configuration file can be found by doing

::

    python download_era5.py -h

This command also provide all short name of available variables.

An example of configuration file is given (download_era5.ini):

.. literalinclude:: ../../prepro/download_era5.ini
   :language: ini

Details on each field are given below :


+-----------------+-------------------------------------------------------------------------------------+
| **Variable**    | **Description**                                                                     |
+=================+=====================================================================================+
| ``output_dir``  | Path to the output directory                                                        |
+-----------------+-------------------------------------------------------------------------------------+
| ``output_name`` | Output prefix                                                                       |
+-----------------+-------------------------------------------------------------------------------------+
| ``Ystart``      | Requested start year (integer of 4 digits)                                          |
+-----------------+-------------------------------------------------------------------------------------+
| ``Mstart``      | Requested start month (integer)                                                     |
+-----------------+-------------------------------------------------------------------------------------+
| ``Yend``        | Requested end year (integer of 4 digits)                                            |
+-----------------+-------------------------------------------------------------------------------------+
| ``Mend``        | Requested end month  (integer)                                                      |
+-----------------+-------------------------------------------------------------------------------------+
| ``Yorig``       | Origin year used in processed file                                                  |
+-----------------+-------------------------------------------------------------------------------------+
| ``n_overlap``   | Overlapping days (at the beginning/end of each month)                               |
+-----------------+-------------------------------------------------------------------------------------+
| ``time``        | Requested time (daily hours '00/01/.../23')                                         | 
|                 |                                                                                     |
|                 | * usual : '00/06/12/18'                                                             |
|                 | * available                                                                         |
|                 |   '00/01/02/03/04/05/06/07/08/09/10/11/12/13/14/15/16/17/18/19/20/21/22/23'         |
+-----------------+-------------------------------------------------------------------------------------+
| ``grd_file``    | Croco grid file use for request extend                                              |
|                 | (with 1 degree buffer)                                                              |
+-----------------+-------------------------------------------------------------------------------------+
| ``variables``   | Array of variable short name  requested                                             |
|                 |                                                                                     |
|                 | Example : ['lsm','sst','tp','strd','ssr','t2m','q','u10','v10'].                    |
|                 |                                                                                     |
|                 | See available variables short name in help of the script                            |
+-----------------+-------------------------------------------------------------------------------------+
| ``conv_cff``    | Array of conversion factor between available and wanted units                       |
|                 |                                                                                     |
|                 | Example : [1.,1.,1000./3600.,1./3600.,1./3600.,1.,1. ,1.,1.] .                      |
|                 |                                                                                     |
|                 | See available variables units in help of the script                                 |
|                 |                                                                                     |
|                 | * Example for tp : m in 1 hour -> kg m-2 s-1 equal to 1000./3600.                   |
|                 | * Example for heat : J m-2 in 1 hour -> W m-2 : equal to 1./3600.                   |
+-----------------+-------------------------------------------------------------------------------------+
| ``units``       | Array of wanted units in results file                                               |
|                 |                                                                                     |
|                 | Example : ['(0-1)','K','kg m-2 s-1','W m-2','W m-2','K','kg kg-1','m s-1','m s-1']  |
|                 |                                                                                     |
|                 | Be careful of coherency with conversion factor conv_cff values                      |
+-----------------+-------------------------------------------------------------------------------------+
|``wave_extract`` | To append wave variables or not (True or False)                                     |
+-----------------+-------------------------------------------------------------------------------------+
| ``wave_var``    | Array of variable short name  requested                                             |
|                 |                                                                                     |
|                 | Example : ['swh', 'mwd', 'pp1d' ,'cdww'].                                           |
+-----------------+-------------------------------------------------------------------------------------+
|``wave_conv_cff``| Array of conversion factor between available and wanted units                       |
|                 |                                                                                     |
|                 | Example : [1.,  1., 1. , 1.]                                                        |
+-----------------+-------------------------------------------------------------------------------------+
| ``wave_units``  | Array of wanted units in results file                                               |
|                 |                                                                                     |
|                 | Example : ['m','Degrees true','s', 'dimensionless']                                 |
|                 |                                                                                     |
|                 | Be careful of coherency with conversion factor wave_conv_cff values                 |
+-----------------+-------------------------------------------------------------------------------------+





Download river discharge from GloFAS
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``download_glofas_river.py`` makes possible to download data for rivers discharges 
from Global Flood Awareness System (GloFAS) see
`CMEMS-GLOFAS <https://ewds.climate.copernicus.eu/datasets/cems-glofas-historical?tab=overview>`_

It uses `CDS API <https://ewds.climate.copernicus.eu/how-to-api>`_ for data request. 

.. note:: 

    Follow instructions on `CDS API <https://ewds.climate.copernicus.eu/how-to-api>`_ 
    to create the file ``$HOME/.cdsapirc`` This file should contains your login and 
    key informations like this :

    ::

      url: https://ewds.climate.copernicus.eu/api
      key: ***your key value***
    


Help on usage and details on configuration file can be found by doing

::

    python download_glofas_river.py -h

An example of configuration file is given (download_glofas_river.ini):

.. literalinclude:: ../../prepro/download_glofas_river.ini
   :language: ini

Details on each field are given below :

+----------------+-------------------------------------------------------------+
| **Variable**   | **Description**                                             |
+================+=============================================================+
| ``Ystart``     | Requested start year (integer of 4 digits)                  |
+----------------+-------------------------------------------------------------+
| ``Mstart``     | Requested start month (integer)                             |
+----------------+-------------------------------------------------------------+
| ``Yend``       | Requested end year (integer of 4 digits)                    |
+----------------+-------------------------------------------------------------+
| ``Mend``       | Requested end month  (integer)                              |
+----------------+-------------------------------------------------------------+
| ``dataset``    | Name of the dataset requested                               |
+----------------+-------------------------------------------------------------+
| ``grd_file``   | Croco grid file use for request extend                      |
|                | (with 1 degree buffer)                                      |
+----------------+-------------------------------------------------------------+
| ``output_dir`` | Path to the output directory                                |
+----------------+-------------------------------------------------------------+
| ``output_name``| Output prefix                                               |
+----------------+-------------------------------------------------------------+
