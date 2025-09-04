Content and architecture
-------------------------

**croco_pytools/prepro** remains in the footsteps of the matlab **croco_tools** by separating all the steps involved in creating a simulation: 

* Build the grid, interpolate and smooth the bathymetry, build the mask
* Build the lateral boundary conditions (3D currents, temperature and salinity, barotropic currents, surface elevation)
* Build the initial conditions (3D currents, temperature and salinity, barotropic currents, surface elevation)

And eventually:

* Build atmospheric forcing
* Build tidal forcing
* Build river forcing


The repository contains:

* The ``yml`` file to create the python environment.

.. list-table::
   
   * - ``environment_tools.yml``
     - File containing the python and Fortran dependencies to create python environment decidated to **croco_pytools/prepro**


* The files containing user parameters to be edited, as well as readers for input datasets. These files will be read and used by the main scripts.

.. list-table::

   * - ``grid.ini``
     - File with useful parameters to build the grid   
   * - ``grid_zoom_agrif.ini``
     - File with useful parameters to build an AGRIF child grid 
   * - ``grid_zoom_offline.ini``
     - File with useful parameters to build an offline child grid 
   * - ``ibc.ini``
     - File with useful parameters to build initial and boundary conditions (IBC)
   * - ``readers.jsonc``
     - Dictionnary to associate and decode the variable names from input datasets (topo, initial and boundary conditions, atmospheric forcing, rivers, tides) with those used in the scripts


* The main python scripts or notebooks to perform the different steps of the preprocessing. 

.. list-table::
   
   * - ``make_grid.py``
     - Script to build CROCO grid and associated nests
   * - ``nb_make_grid.ipynb``
     - Notebook version of the script to build CROCO grid, it allows visualizing the grid, and edit its mask and bathymetry
   * - ``nb_make_grid_zoom.ipynb``
     - Notebook version of the script to build CROCO child grids (zooms), it allows visualizing the nested grid, and edit its mask and bathymetry
   * - ``make_bry.py``
     - Script to build the lateral boundary conditions (surface elevation, 3D currents, barotropic currents, temperature and salinity, other tracers)
   * - ``make_ini.py``
     - Script to build the initial 3D conditions (surface elevation, 3D currents, barotropic currents, temperature and salinity, other tracers)
   * - ``make_zoom_cond.py``
     - Script to build initial and lateral boundary conditions for nested grid (offline nest or AGRIF nest)
   * - ``make_tides.py``
     - Script to build the tidal forcing (amplitude and phase) for elevation and barotropic current
   * - ``make_rivers.py``
     - Script to create netcdf file containing runoff flows
   * - ``make_Aforc.py``
     - Script to create netcdf file containing atmospheric forcing variables in a format that CROCO can read

* The sub-directories with all sub-routines.

.. list-table::
   
  * - **Modules**
    - Directory containing all python sub-routines to run the **croco_pytools/prepro**. Fortran routines are in the sub-directory **tools_fort_routines**
 

