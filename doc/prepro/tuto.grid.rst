Build the grid
--------------

The first step in creating a configuration is to build the grid for the region of interest.
Subsequent steps, such as defining initial and boundary conditions, depend on the grid and use the CROCO grid file.

To create your grid, you can use:

* ``make_grid.py``: script for batch execution without any user interaction
* ``nb_make_grid.ipynb``: notebook version that allows user interaction: visualizing the grid, eventually manually editing the bathymetry and mask

Both scripts perform the same following steps:

* Define the grid position, and compute longitude and latitude
* Interpolate the bathymetry onto CROCO grid
* Build the land-sea mask
* Smooth the bathymetry based on chosen criteria

The notebook version allows additional features:

* Manually edit the land-sea mask and the bathymetry to modify artifacts, sharp transitions, etc.


In the following you will be guided to use these scripts to create your grid. 

Environment
^^^^^^^^^^^

.. warning::  First be sure that you have installed the required Python environment using the ``install.py`` script, 
              and activate it (e.g. ``micromamba activate croco_pyenv``).


User-defined parameters
^^^^^^^^^^^^^^^^^^^^^^^

All the requested user-defined parameters to build the grid are gathered in a configuration file, here named ``grid.ini``. 

This file contains: 

.. literalinclude:: ../../prepro/grid.ini
   :language: ini

The **[Grid_Options]** section defines if the grid is the main grid (parent grid) or a nested grid (zoom or child grid):

+--------------+-------------------------------------------------------------------+
| **Variable** | **Description**                                                   |
+==============+===================================================================+
| ``zoom``     |  True/False flag to define if the grid is a zoom or the main grid |
+--------------+-------------------------------------------------------------------+
| ``agrif``    | True/False flag to define if the grid is an agrif nested grid     |
+--------------+-------------------------------------------------------------------+


For starting building the main/parent grid, put ``False`` to both these fields. 

The **[Grid_Position]** section defines parameters to position the grid.
It is used when no AGRIF zoom is asked.

+--------------+---------------------------------------------------------------+
| **Variable** | **Description**                                               |
+==============+===============================================================+
| ``tra_lon``  | Central longitude of the grid                                 |
+--------------+---------------------------------------------------------------+
| ``tra_lat``  | Central latitude of the grid                                  |
+--------------+---------------------------------------------------------------+
| ``size_x``   | Size of the domain along x in km                              |
+--------------+---------------------------------------------------------------+
| ``size_y``   | Size of the domain along y in km                              |
+--------------+---------------------------------------------------------------+
| ``nx``       | Number of points along x                                      |
+--------------+---------------------------------------------------------------+
| ``ny``       | Number of points along y                                      |
+--------------+---------------------------------------------------------------+
| ``rot``      | Rotation angle of the grid (trigonometric convention)         |
+--------------+---------------------------------------------------------------+


The grid will be created as a rectangular, orthogonal grid with minimal gridsize 
variation. 
It uses a Mercator projection around the equator and then rotates the sphere 
around its three axes to position the grid wherever it is located.
The grid resolution is given by dividing the domain size by the number of point 
in each direction (``size_x/nx``, in km). 


The **[Grid_Smoothing_Params]** section defines the bathymetry smoothing 
parameters:

+----------------+--------------------------------------------------------------------------------+
| **Variable**   | **Description**                                                                |
+================+================================================================================+
| ``hmin``       | Minimum depth [m] used at the shore. Depends on resolution                     |
|                | (e.g., ``dx=100km → hmin=300``, ``dx=25km → hmin=150``). Affects smoothing,    |
|                | which works on ``grad(h)/h``.                                                  |
+----------------+--------------------------------------------------------------------------------+
| ``hmax``       | Maximum depth [m]. Limits bathymetry to prevent extrapolation below            |
|                | available input levels.                                                        |
+----------------+--------------------------------------------------------------------------------+
| ``interp_rad`` | Interpolation radius (in grid points) for the CROCO grid. Typically between    |
|                | 2 and 8.                                                                       |
+----------------+--------------------------------------------------------------------------------+
| ``rfact``      | Maximum slope parameter, ``r-fact = grad(h)/h``, used during smoothing.        |
|                | Lower values yield smoother results.                                           |
+----------------+--------------------------------------------------------------------------------+
| ``smooth_meth``| Smoothing method to use. Options: ``'smooth'``, ``'lsmooth'``,                 |
|                | ``'lsmooth_legacy'``, ``'lsmooth2'``, ``'lsmooth1'``, ``'cond_rx0_topo'``.     |
|                | See `online documentation <https://croco-ocean.gitlabpages.inria.fr/           |
|                | croco_pytools/prepro/tuto.grid.html>`_ for more details.                       |
+----------------+--------------------------------------------------------------------------------+


Since CROCO is a sigma-coordinate model, it is sensitive to pressure gradient errors. 
Although these are accounted for and reduced by the numerical methods used in the model, 
it is however necessary to smooth the bathymetry so that the slope is everywhere less than a defined r-factor. 
The default value for r-factor is set to 0.2 but can be changed by the user. The lower the value, the smoother the topography.
Before smoothing, routine uses hmin and hmax to bound topography before smoothing. 
Topography values lower than hmin, repectively higher than hmax, will be set to hmin, repectively hmax. Then smoothing is performed. 
Several smoothing methods exists in CROCO, which can be divided into two categories:

* rx-condition: smoothes the raw topography until the slope criterion is met
* log-smooth: transforms the topography into its logaritm and smoothes it

Here is a brief description of the various available smoothing method:

.. list-table::
  
   * - ``smooth``
     - mask-dependent r-factor based on rx-condition, using Neumann boundary condition at the coastline
   * - ``lsmooth``
     - mask-dependent r-factor based on log_smooth condition
   * - ``lsmooth2``
     - same as lsmooth, but instead of explicitly computing diagonal fluxes apply cross-averaging to 90-degree fluxes
   * - ``lsmooth1``
     - same as lsmooth, but without diagonal fluxes
   * - ``lsmooth_legacy``
     - same as lsmooth but mask independant
   * - ``cond_rx0_topo``
     - it compares pair-wise adjacent points in either X or Y direction and if r-factor exceeds the prescribed maximum,
       the shallower depth between the two points is increased so that r-factor remains within the limit. 
       Because of inter-dependency among the points the process is repeated iteratively.

.. note:: To avoid errors close to the coastline, it is better to choose data with continuity on land.


The bathymetry is then interpolated on the CROCO grid using weighted averaging.
Weights are computed with a Hann window and more precisely with its polynomial fit (less costly). 
When input data is coarser than CROCO grid and no data is found in the radius window, a bi-linear interpolation 
is performed with the four closest points.

Mask creation is handled by the python library regionmask and can handle any shapefile to define it. 
CROCO can manage wetting and drying process in coastal areas, in this case the land/sea boundary in CROCO 
should be extended further than the usual coastline. In that case, the coastline data will be ignored, 
and the topography data will be used instead. 
The minimum depth, hmin, thus needs to be set to a value lower than zero. The mask will be drawn at hmin altitude.

The **[Grid_Single_Connect]** section defines parameters used for eventually masking isolated water bodies:

.. list-table::
  
   * - ``sgl_connect``
     - True/False flag to activate/deactivate functionality 
   * - ``sgl_index1``
     - Index of the starting point (in the main water body) in x-direction 
   * - ``sgl_index2``
     - Index of the starting point (in the main water body) in y-direction


In some cases, mask generation can leave water bodies inside the land (lakes for example) which are not connected 
to the main water body. If not wanted, the isolated water bodies can be masked using the `single_connect` functionnality. 
It takes a user-specified initial point, which is assumed to be in the main water body and, starting from this point, 
considers the adjacent non-masked points as “water”. Extending further, non-masked point are also marked as “water” 
if at least one its neighbouring points is already marked as “water”. At the end, remaining non-connected water bodies, 
not marked as “water”, because not connected to the main water body, are masked.

The **[Grid_Files]** section defines directories and path of inputs and 
outputs files:

+---------------------+-------------------------------------------------------------+
| **Variable**        | **Description**                                             |
+=====================+=============================================================+
| ``topo_file``       | Path/name of the source bathymetry file                     |
+---------------------+-------------------------------------------------------------+
| ``topo_file_reader``| Keyword for the data reader to use in ``readers.jsonc``     | 
|                     | file for dimension name correspondance                      |
+---------------------+-------------------------------------------------------------+
| ``shp_file``        | Path/name of the source coastline file                      |
+---------------------+-------------------------------------------------------------+
| ``grd_file``        | Path/name of the CROCO grid file that will be created       |
+---------------------+-------------------------------------------------------------+


To build a CROCO grid two input data are necessary:

* bathymetry data (netcdf), examples available in DATASETS_CROCOTOOLS/Topo, and 
  any other data can be used but you will probably have to specify the adquat 
  relation name between file and expected value for this tools in ``reader.jsonc`` file
* coastline data (shapefile), example available in DATASETS_CROCOTOOLS/gshhs


Build the grid with ``make_grid.py``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* Edit the ``grid.ini`` configuration file. 
* Launch the script:

  ::

    ./make_grid.py grid.ini


.. note:: A "Permission denied: '/path/to/your/CROCO_FILES/croco_grd.nc'" generally means that you have not 
          created your /path/to/your/CROCO_FILES directory. Create it before executing the script. 


Build the grid with ``nb_make_grid.ipynb``
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

* Run the cell for importing dependencies: 

  ::

    %matplotlib widget  
    %load_ext autoreload
    %autoreload 2

    # Import custom modules
    from Modules.croco_class import CROCO

* Run the cell to read and edit the **[Grid_Files]** section defines directories and path of inputs and outputs files

  ::

      # Read the config file and create a CROCO instance
      croco = CROCO("grid.ini")

      # Edit the appropriate section in the config file
      croco.edit_section_widget("Grid_Files")

Edit the paths to your topographic/bathymetric data, coastline shapefile, and output path for CROCO grid. 

Click the ``Save changes`` button to save your new settings in the configuration local dictionnary. 

* Run the cell to edit the **[Grid_Position]** section defining parameters to postion the grid:

  ::

      # Edit the appropriate section in the config file
      croco.edit_section_widget("Grid_Position")

Edit the grid settings. 

Click the ``Save changes`` button to save your new settings in the configuration local dictionnary. 

* Run the cell to create the grid:

  ::

      # Create lon/lat grid
      croco.create_grid()

* Run the cell to display the grid position on a map:

  ::

      # Display the grid
      croco.plot_grid_outline()

If you are happy with the grid position, continue, otherwise change the grid parameters and run the last 2 cells again. 

* Run the cell to edit the **[Grid_Smoothing_params]** section defining the bathymetry smoothing parameters:

  ::

      # Edit the appropriate section in the config file
      croco.edit_section_widget("Grid_Smoothing_params")

Edit the smoothing parameters settings.

Click the ``Save changes`` button to save your new settings in the configuration local dictionnary. 

* Run the cell to edit the **[Grid_Single_Connect]** section defining parameters used for eventually masking isolated water bodies:

  ::

      # Edit the appropriate section in the config file
      croco.edit_section_widget("Grid_Single_Connect")


Edit the parameters for masking isolated water bodies settings.

Click the ``Save changes`` button to save your new settings in the configuration local dictionnary. 

* Run the cell to interpolate the bathymetry, create the mask, and smooth the bathymetry:

  ::
            
      # Interpolate bathymetry, create mask and smooth bathymetry
      croco.create_mask_and_topo()

The smoothing coefficients are printed as output so you can check if the criteria.

* Run the cell to display the bathymetry and mask on a map:

  ::

      # Display the bathymetry and mask
      croco.plot_h()


If you are happy with the bathymetry and mask, continue to save cell, otherwise change the smoothing 
parameters or single connect parameters and run the last cell again. 

If you further want to manually edit some bathymetry or mask points, go to the next section of the notebook "Edit mask and bathymetry". 

* Run the cell to save your grid in a netcdf file, and save your settings for building the grid in a new configuration file:

.. warning:: 
   
   You need to have clicked the ``Save changes`` buttons on each section to actually update the dictionnary and save it properly!

   ::

       # Save CROCO grid in a netcdf file define as grd_file
       croco.save_grid_nc()

       # Save your CROCO grid settings for later use
       croco.save_config("grid_new.ini")


.. note:: 
   
   A "Permission denied: '/path/to/your/CROCO_FILES/croco_grd.nc'" generally means that you have not 
   created your /path/to/your/CROCO_FILES directory. Create it before executing the cell for saving. 


Mask and bathymetry manual edition
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
You may want to manually edit the mask or bathymetry of your CROCO grid (e.g. to remove unwanted artifacts, or too sharp transitions). 

Interactive tools are provided in ``nb_make_grid.ipynb`` to do so: a point by point editor, and a rectangle selector editor 
to change a larger area at once. 

* Run the cell to edit the bathymetry:

  ::

      # Edit the bathymetry
      croco.map_editor("h")

You can then choose the ``Mode`` to ``point`` (point by point change) or ``rectangle`` (rectangle area change at once). 

Clike on a point or select a rectangle on the map to edit. 

Choose the new value in ``New value``, and click ``Update`` to update it on the map. 

You can ``Undo`` your change, or ``Save`` it into a dedicated file which path/name has to be given in ``Save path``. 

Note that you can zoom-in/zoom-out on the map with the usual left plot tools to more precisely edit a given area. 
When using the side-plot tools, dot not forget to click once again on it (e.g. zoom tool) before being able to use 
point or rectangle selector. 

* You can similarly edit the mask with the cell:

  ::

      # Edit the mask
      croco.map_editor("maskr")

* After editing the mask and/or bathymetry, apply the final bathymetry smoothing (note: smoothing is mask-dependent) by running:

  ::

      # Smooth the bathymetry after bathy/mask edition
      croco.smooth_after_mask_edit()

* Display the final smoothed bathymetry and mask with the cell:

  ::

      # Display the new bathymetry and mask
      croco.plot_h()

* Eventually edit the CROCO grid file name:

  ::

      # Edit the appropriate section in the config file
      croco.edit_section_widget("Files")

Click the ``Save changes`` button to save your new settings in the configuration local dictionnary. 

* Finally save your new CROCO grid file:

  ::

      # Save CROCO grid in a netcdf file define as grd_file
      croco.save_grid_nc()

      # Save your CROCO grid settings for later use
      croco.save_config("grid_new.ini")


Build a nested grid
^^^^^^^^^^^^^^^^^^^

To build a nested grid you will have to define in **[Grid_Options]** section the
variable zoom to True, as well as fill additionnal sections: **[Grid_Zoom_Params]**, **[Grid_Zoom_Agrif]**.

To do so, follow the "Build a nest" tutorial. 
