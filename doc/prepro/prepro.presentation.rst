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


The repository contains several directories: 

.. list-table::

  * - **env**
    - Contains ``yml`` file to create python environment decidated to **croco_pytools/prepro**
  * - **Modules**
    - Contains all python routines to run the **croco_pytools/prepro**. Fortran routines are in the sub-drectory **tools_fort_routines**
  * - **Readers**
    - Contains "readers" to decode the input datasets (topo, initial and boundary conditions, atmospheric forcing, rivers, tides)

The main directory contains the main scripts that will be used:

.. list-table::
   
   * - ``install.py``
     - Script to facilitate the installation of python environnement with conda and the compilation of fortran routines
   * - ``make_grid.py``
     - Script to build CROCO grid and associated nests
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

.. note:: **Dependencies**
       
             **croco_pytools/prepro** is using several python packages (see ``env/croco_pyenv.yml``), as well as some Fortran scripts  which have been
             interfaced with python through `f2py <https://numpy.org/doc/stable/f2py/>`_ and must therefore be compiled. 
             This is performed within the ``install.py`` script.

