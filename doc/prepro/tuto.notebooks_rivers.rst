===================================================
Tutorial: How to Use make_rivers Jupyter Notebook
===================================================

Introduction
==============
Unlike data from global ocean reanalyses, river data are heterogeneous and do not follow the same formalism. 
The ``make_rivers.py`` is a script that attempts to compensate for this lack 
of formalism by being able to read input data from river reanalysis 
(e.g. `CEMS <https://cds.climate.copernicus.eu/cdsapp#!/dataset/cems-glofas-historical?tab=overview>`_),
or observations (e.g. in Europe `Marinesitu <https://marineinsitu.eu/dashboard/>`_).

.. warning::

    Unlike the matlab tool, this script does not allow you to build a river 
    forcing file from a climatology. However, it is possible possible to 
    create a one-year, 365.25-day cycle.

.. note::

    The script is currently unable to manage variations in river temperature 
    and salinity. The cpp key to be used during simulation is 
    ``PSOURCE_NCFILE``. This allows us to take into account only a flow with a 
    default temperature and salinity set in ``croco.in``. 

🔎 Input Files
===========================

Unlike previous scripts, ``make_rivers`` does not use a reader to decrypt 
data. This would make the task more complicated, since on a zone, several 
types of data can co-exist. The list of rivers to be taken into account is 
given to the script in a text file following this formalism:
::

  # input_file     |    Lon    |  Lat/Qmin  |
  river.nc            -2.05        47.30
  loire.dat           -2.05        47.30
  Rhone.txt            4.82        43.37
  2ddata.nc             X            10
  
Each column represents, respectively, the river file, the longitude, and the 
latitude of the river mouth. 
The script can also process text data, where each line represents the river flow at a specific date such as::

  1950/01/01 12:00:00 730.000000
  1950/01/02 12:00:00 695.000000
  1950/01/03 12:00:00 675.000000
  1950/01/04 12:00:00 645.000000
  1950/01/05 12:00:00 610.000000
  1950/01/06 12:00:00 600.000000

Each line must follow the format ``YYYY/MM/DD hh:mm:ss Qsrc`` where Qsrc is 
the river flow at the time `YYYY/MM/DD hh:mm:ss`

.. note:: 

    In the case of a netcdf file, the variable containing the river flow must 
    have an element from this list as a unit attribute.
    ``['m3 s-1','m**3 s**-1','m3/s']``.

If the input file is a 2-D reanalysis of a region, and no longitude is 
specified, the code will automatically determine the position of rivers 
meeting the minimum flow condition. In the example above, in the ``2ddata.nc`` line 
we therefore indicate ``X`` for longitude data and ``10 m3/s`` for the 
minimum flow to be considered.

✅📋 Dependencies
===========================
The first cell activates the required backend environments and configures the import paths for modules, readers, and widget tools.
It also loads the CROCO functions/methods necessary for running widgets and for editing and smoothing the grid.

✏️🔧 User's Changes
===========================

Before running ``make_rivers.py``, **USER CHANGES** section (drop-down menu) needs to be filled. 

.. figure:: figures/notebooks/setup_river_widget.png
   :scale: 40 %

➡️ **Note**: The inputs are saved in a namelist called `config_rivers_notebook.ini`, which you can also use again to directly load the params in the widget.

.. figure:: figures/notebooks/config_save_ini.png
   :scale: 40 %


CODE BODY
===========================

Cell 1: Collect widgets inputs
-------------------------------


Here the user inputs params, entered manually or loaded from the config_rivers_notebook.ini file are injected into variables 
+ river(s) detection and loading

.. code-block:: python

   (
    Yorig, Ystart, Mstart, Yend, Mend,
    rstr, rend, time_units,
    input_dir, input_file, Crange,
    croco_dir, croco_grd, crocogrd, geolim,
    river_filename, river_file_format,
    rivers_cyl, rivers_output_frequency,
    add_ts,
    list_river_files, lon_river, lat_river,
    river_obs, river_ext
   ) = result

Cell 2: "🧭 Change the river flow direction or 🗑️ remove a river?"
--------------------------------------------------------------------
 
This is an option in the case the user would like to modify the output flow direction at rivermouth manually.

Firstly the user has to answer if he needs to make a operation on the current detected rivers. 
If he answers yes: a widget is launched for editing river flow direction (select the rivers in the drop down menu) or to delete a river.


 .. figure:: figures/notebooks/modify_delete_rivers.png
   :scale: 40 %

* Green cross: position in the input text file
* Red dot with black arrow: first guess position at land/ocean interface and direction

Edit qbardir et dsrc to indicate the right rivermouth flow direction.

If the user doesn't need to keep the selected river, he can delete it by clicking on the red button.

To pass to the next river click on the drop-down menu.

This interactive visualization tool allows users to explore and edit river-related spatial data on a mesh grid. The interface provides controls to select rivers, modify their parameters, add or delete points, and toggle the display of the underlying mesh.

Functionality Overview
~~~~~~~~~~~~~~~~~~~~~~

- **River Selection:** Choose a river from a dropdown menu to visualize its location and attributes.
- **Parameter Editing:** Adjust the river's directional source (`dsrc`) and flow magnitude (`qbardir`) using input fields.
- **Mesh Display Toggle:** Enable or disable the display of the mesh grid edges.
- **Add Points:** Add multiple points along the river by right-clicking on the map.
- **Delete Points:** Remove previously added points by right-clicking near them.
- **Delete River:** Remove the selected river from the dataset.

Map Interaction
~~~~~~~~~~~~~~~

- Right-click on the map to interact with the river data depending on the selected mode:
  - **Add Point Mode:** Add new points with the current river parameters.
  - **Delete Point Mode:** Remove existing points close to the clicked location.
  - **Replace Mode (default):** Move the main river point to the clicked location.

Detailed Description of Distance Calculation
----------------------------------------------

The function uses a geographic distance calculation to find the closest mesh cell to a clicked location. It computes the great-circle distance between longitude/latitude coordinates using the haversine formula, converting degrees into meters. This allows accurate spatial referencing between user clicks and mesh points.

Controls Layout
~~~~~~~~~~~~~~~

The control panel includes:

- **River Dropdown:** Select the river to edit.
- **dsrc (IntText):** Integer input controlling the directional source (0 or 1).
- **qbardir (FloatText):** Float input for the flow magnitude along the directional source.
- **Delete Button:** Remove the current river from the dataset.
- **Show Mesh Toggle:** Toggle the visibility of the mesh grid edges.
- **Add Point Toggle:** Activate point addition mode.
- **Delete Point Toggle:** Activate point deletion mode.

Visualization Details
~~~~~~~~~~~~~~~~~~~~~

- The river points and main point are plotted using different markers and colors.
- Directional flow is represented by quivers (arrows) on the map.
- Mesh grid is displayed with or without edges depending on the toggle.

Usage Notes
~~~~~~~~~~~

- Changing the `dsrc` or `qbardir` values updates the parameters for both the main river point and all additional points.
- Added points are stored with their coordinates, parameters, and index positions.
- The interface dynamically updates to reflect changes in selection or parameter values.

Cell 3: Rivermouth index (position) correction - Interface Visualization and Editing
---------------------------------------------------------------------------------------

This cell is usefull for correcting the rivermouth position in realtion to the mask.

After river points are selected, the function :code:`locateji_croco` is used to refine their placement on the CROCO model grid. It adjusts the :code:`ii` and :code:`jj` indices of each river to ensure they fall on valid ocean cells, taking into account the flow direction and grid masks.

This step is crucial to avoid placing river runoff on land or invalid points. It also ensures compatibility with the CROCO model's Arakawa C-grid structure, correcting to the closest appropriate face (U or V grid). The function can optionally plot before/after positions for visual verification.

Cell 4: NetCDF River File Generation
-------------------------------------

The function :code:`generate_river_netcdf` creates CROCO-compatible river forcing files in NetCDF format. It supports three file modes: :code:`MONTHLY`, :code:`YEARLY`, and :code:`FULL`. Based on the selected time range, it slices the river data, writes runoff (`Qbar`) and optionally temperature/salinity fields to a new file, and updates the appropriate NetCDF variables.

It also creates a helper text file (:code:`for_croco_in.txt`) used by :code:`croco.in`. This function is essential for preparing input data for simulations with time-varying river discharge and optional tracer contributions.


Outputs
============

After finishing editing river positions, a summary of rivers in the domain can 
be shown by activating the corresponding cell.

At the end of the script you will have:

* ``croco_runoff.nc`` containing river inputs
* ``for_croco_in.txt`` a text file to copy in ``psource`` section of ``croco.in``
* ``config_rivers_notebook.ini`` saving the inputs entered by the user at very firt step.