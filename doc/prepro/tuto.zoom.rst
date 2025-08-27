Build a nest
------------

To represent fine-scale phenomena, CROCO offers the ability to create zooms of increased resolution. 
Two options exist:

* **AGRIF zoom**: AGRIF is a library that allows to run CROCO with several embedded domains together. (see documentation in 
  `CROCO documentation <https://croco-ocean.gitlabpages.inria.fr/croco_doc/model/model.nesting.html>`_)
  Parent and child(s) domain are run simultaneously, coupling the domains at the barotropic time step. 

    * advantages: 2-way feedback to the parent domain is possible and can significantly improve results of the larger domain,
    coupling at the highest possible frequency, consistency of numerics, any number of nesting levels is allowed.
    * drawbacks: requires to run the parent and child(s) grids simultaneously, nesting ratio should be 3 or 5,  
    in the current state, the AGRIF zooms in CROCO must have the same vertical resolution as the parent.

* **offline zoom**: Creating a grid of the desired resolution, which boundaries are inside a 
  grid from a larger CROCO domain, already modelled. In such case, the higher-resolution grid takes as 
  initialization and boundary conditions, those from the larger CROCO simulation. The simulations are independent
  and no feedback from the higer-resolution grid towards the coarser grid is possible. The simulations run separately. 
  
    * advantages: independency, no constraints on the chosen resolution, 
    * drawbacks: no feedback to the larger domain, boundary forcing of the zoom depends on the frequency of the parent 
    grid's history, which may filter out some of the waves present in the parent grid. 


AGRIF zoom
^^^^^^^^^^

Child grid
""""""""""

* Edit the ``grid_zoom_agrif.ini`` configuration file. 

To build an AGRIF nested grid you will have to define in **[Grid_Options]** section:

::

  zoom = True
  agrif = True

Then you will have to fill the **[Grid_Zoom_Params]** section:

.. list-table::

   * - ``north_obc``
     - True/False: define North boundary status: opened or closed
   * - ``south_obc``
     - True/False: define South boundary status: opened or closed
   * - ``west_obc``
     - True/False: define West boundary status: opened or closed
   * - ``east_obc``
     - True/False: define East boundary status: opened or closed
   * - ``merging_area``
     - number of child-grid points representing the bathymetry merging zone with that of the parent grid 
   * - ``parent_grid``
     - Path/name of the CROCO parent grid file
  

.. note:: 
   
   To create your nested grid file your parent grid file must exists.

Open boundaries and ``merging_area`` help to modifies 
child grid bottom topography in the vicinity of forced open boundaries to 
exactly match topography interpolated from the parent grid right at the 
boundary, while at the same time, making smooth transition into the interior of 
child grid domain where the topography is expected to be less smoothed as the resolution
is higher. This topographic match is essential for flux conservation.

Then fill the **[Grid_Zoom_Agrif]** section to place your AGRIF zoom within the parent grid: 

.. list-table::

   * - ``coef``
     - refinement coefficient between the parent and the child grid. It should be 3 or 5
   * - ``imin``
     - starting index of the parent grid in x-direction
   * - ``imax``
     - ending index of the parent grid in x-direction
   * - ``jmin``
     - starting index of the parent grid in y-direction
   * - ``jmax``
     - ending index of the parent grid in y-direction

.. note:: 

  AGRIF requires a perfect match of the psi points at boundaries. The procedure to build the AGRIF grid may thus 
  slightly change the grid location or number of points to match this criterion. 


Fill the **[Grid_Files]** section: 

.. list-table::

   * - ``topo_file``
     - Path/name of the source bathymetry file you want to use 
   * - ``topo_file_reader``
     - keyword for the data reader to use in ``readers.jsonc`` file for dimension name correspondance
   * - ``shp_file``
     - Path/name of the source coastline file you want to use
   * - ``grd_file``
     - Path/name of the CROCO child grid file that will be created 

Fill the **[Grid_Smoothing_Params]** section: 

.. list-table::
  
   * - ``hmin``
     - Minimum depth [m] used at the shore. Depends on resolution (e.g., ``dx=100km → hmin=300``, ``dx=25km → hmin=150``). 
     Affects smoothing, which works on ``grad(h)/h``.   
   * - ``hmax`` 
     - Maximum depth [m]. Limits bathymetry to prevent extrapolation below available input levels.
   * - ``rfact``
     - Maximum slope parameter, ``r-fact = grad(h)/h``, used during smoothing. Lower values yield smoother results.  
   * - ``smooth_meth``
     - Smoothing method to use. Options: ``'smooth'``, ``'lsmooth'``, ``'lsmooth_legacy'``, ``'lsmooth2'``, ``'lsmooth1'``, 
     ``'cond_rx0_topo'``. See `online documentation <https://croco-ocean.gitlabpages.inria.fr/croco_pytools/prepro/tuto.grid.html>`_ f
     or more details.

Fill the **[Grid_Single_Connect]** to eventually mask isolated water bodies:

.. list-table::
  
   * - ``sgl_connect``
     - True/False flag to activate/deactivate functionality 
   * - ``sgl_index1``
     - Index of the starting point (in the main water body) in x-direction 
   * - ``sgl_index2``
     - Index of the starting point (in the main water body) in y-direction


* Launch the script:

  ::

    ./make_grid.py grid_zoom_agrif.ini


* When saving the grid, two files are created: 

  * the child grid file: ``croco_grd.nc.1``
  * a file named ``AGRIF_FixedGrids.in``. This file contains information on the zoom position and refinment. 
  This file is needed by CROCO to run with AGRIF.

.. warning::

    In the current state, the generation of ``AGRIF_FixedGrids.in`` works well when 
    having only one AGRIF zoom, but not with several successive zooms. You may have to edit it "by hand".


Child IBC
""""""""""

For AGRIF zoom, only the initial file has to be created. The boundary conditions are provided online by the parent domain. 

.. note::

  In AGRIF case, ``ts``, ``tb``, ``hc``, ``n`` need to be the same than parent 
  ini/bry files

Offline zoom
^^^^^^^^^^^^

Child grid
""""""""""

* Edit the ``grid_zoom_offline.ini`` configuration file. 

To build an AGRIF nested grid you will have to define in **[Grid_Options]** section:

::

  zoom = True
  agrif = False

Then you will have to fill the **[Grid_Zoom_Params]** section:

.. list-table::

   * - ``north_obc``
     - True/False: define North boundary status: opened or closed
   * - ``south_obc``
     - True/False: define South boundary status: opened or closed
   * - ``west_obc``
     - True/False: define West boundary status: opened or closed
   * - ``east_obc``
     - True/False: define East boundary status: opened or closed
   * - ``merging_area``
     - number of child-grid points representing the bathymetry merging zone with that of the parent grid 
   * - ``parent_grid``
     - Path/name of the CROCO parent grid file
  

.. note:: 
   
   To create your nested grid file your parent grid file must exists.

Open boundaries and ``merging_area`` help to modifies 
child grid bottom topography in the vicinity of forced open boundaries to 
exactly match topography interpolated from the parent grid right at the 
boundary, while at the same time, making smooth transition into the interior of 
child grid domain where the topography is expected to be less smoothed as the resolution
is higher. This topographic match is essential for flux conservation.


Then fill the **[Grid_Position]** to determine the grid location, and fill the other sections 
(**[Grid_Files]**, **[Grid_Smoothing_Params]**, **[Grid_Single_Connect]**) 
as you would do to build your main grid. 


* Launch the script:

  ::

    ./make_grid.py grid_zoom_offline.ini


* Check your grid file. 

Child IBC
""""""""""

For offline zooms, initial and boundary conditions have to be created. 

The script ``make_zoom_ibc.py`` is designed for that purpose. It allows interpolations 
from one CROCO grid (the parent) to another CROCO grid (the child). 
It is generally fast, being based on fortran routines.

.. warning:: 

    As this script is using fortran routines, they **must** be compiled. See 
    ``Install the environnement`` section for some help.

To use ``make_zoom_ibc.py``, **USER CHANGES** section needs to be filled:

* **Generic informations**
  ::
    
    prt_grd = 'croco_grd.nc'         # Parent grid file
    chd_grd = 'croco_chd_grd.nc'     # Child grid file
    ts = 6; tb = 4; hc = 75; n = 50  # Child vertical coordinates parameters

    tracers=['temp','salt'] # if no tracers leave empty. string must be 4 or less

In this section you specify the parent and child grid names (respectively 
``prt_grd`` and ``chd_grd``) along with the desired vertical coordinates parameters 
( sigma_surf ``ts``, sigma_bot ``tb``, critical depth ``hc`` and number of levels ``n``,
see `sigma-coordinates <https://croco-ocean.gitlabpages.inria.fr/croco_doc/model/model.grid.html>`_) 
for the child grid.

Several tracers can be specified in ``tracers`` list. Tracer names must be 
four characters long or less.

* **Initial file**
  ::

    ### Ini file ###
    make_ini = True  # Do you want to build ini file
    prt_his_ini = 'croco_his_20050201_20050205.nc' # History file to use to create the start of the child simulation
    rec = 1          # record index in the prt_his_ini file

Here you indicate if you want to build an initial file for your child grid by 
setting ``make_ini = True``. 

You also need to specify which parent history file to use (``prt_his_ini``) and 
which record to take (``rec``).

.. note::

    ``prt_his_ini`` can also be a CROCO initial file if you are using AGRIF.

* **Boundary file**
  ::

    ### Bry file ###
    make_bry = False  # Do you want to build bry file
    obc_cond = 'SWEN' # First letters of the boundaries that are opened (S=South, W=West, E=East, N=North)
    # list of all the files you desired to build you bry file
    #    can handle all bash sign such as ?,*,[]
    #    the only constraint is that each string may be less than 160 characters
    prt_his_bry = ['croco_his_2005021*','croco_his_2005020?*']

Here you indicate if you want to build a boundary file for your child (only necessary for offline zooms, not
necessary for AGRIF zoom).

Specify the CROCO history files you want to use in ``prt_his_bry`` list. 
To facilitate input selection we use python `glob module <https://docs.python.org/3/library/glob.html>`_ 
which finds all the pathnames matching a specified pattern according to the 
rules used by the Unix shell. 

You also need to specify which boudaries are opened with ``obc_cond``.
Where ``obc_cond`` string should have up to 4 letters (S, W, E, N only, upper 
or lowercase letters for Southern, Western, Eastern, Northern edges) indicating 
which ones have open boundaries.


To use ``make_zoom_ibc.py`` do:
::

  python make_zoom_ibc.py
