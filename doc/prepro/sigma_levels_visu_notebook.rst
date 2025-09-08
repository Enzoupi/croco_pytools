================================================================================
Tutorial: How to Use the Sigma Levels Visualizer Widget with Jupyter Notebook
================================================================================

CROCO (Coastal and Regional Ocean COmmunity model) uses a **terrain-following vertical coordinate system**, based on **S-coordinates** (sigma levels).

Why CROCO Uses Sigma Coordinates
================================
- **Better representation of bottom and surface boundary layers**:  
  Since sigma coordinates conform to the seafloor and sea surface, the model can more accurately simulate dynamics near both boundaries — especially important in coastal regions with complex bathymetry.

- **Improved resolution near topography**:  
  Sigma layers adapt in thickness based on depth — thinner near the surface and bottom — offering more detail where it's most needed. *(Wikipédia)*

.. warning::
   Terrain-following layers can introduce **spurious pressure gradient errors**.  
   CROCO applies **bathymetric smoothing** and employs specialized numerical techniques to mitigate these issues.

Overview of the Sigma Levels Visualizer Widget
==============================================
This notebook is a tool to visualize the impact of each parameter on the sigma levels distribution over the water column, from the bathymetry to the surface.

You can test the parameters with a simple flat bottom (default example) or from profiles extracted interactively from a CROCO grid of your choice:

- Click on the map and select the length and direction (vertical or horizontal) of your profile.
- Adjust the ``rfact`` smoothing condition interactively to see its impact: plotting the smoothed bathymetry and its associated sigma levels alongside the raw bathymetry.

Each time this parameter is modified, the smoothing algorithm is applied until the criterion is respected (or nearly so).

---

Vertical Coordinates Definitions
================================

Two vertical transformations are available:

- **Old transformation**: used by default.
- **New transformation**: activated via the ``NEW_S_COORD`` CPP key.

When ``NEW_S_COORD`` is **enabled**, the vertical coordinate becomes:
- A **nonlinear vertical transformation** from surface to bottom.
- Incorporates:
  - Free surface
  - Ocean bottom
  - Stretching functions:
    - ``s``: fractional vertical stretching coordinate
    - ``theta_s``: surface stretching parameter
    - ``theta_b``: bottom stretching parameter
    - ``hc``: vertical coordinate parameter controlling transition depth
    - ``Cs``: monotonic, non-dimensional stretching function

.. warning::
   All vertical grid parameters **must be identical** in both ``param.h`` and ``croco.in``.  
   Any mismatch can cause serious bugs.

---

Parameters Overview
===================

Here is an overview of the different parameters required to control the sigma levels.  
If you want to better understand how they are used and see the equations to convert sigma levels to classical z levels, see the CROCO documentation:  
`Documentation CROCO - Grid and Coordinates <https://croco-ocean.gitlabpages.inria.fr/croco_doc/model/model.grid.html>`_

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Parameter
     - Description
   * - ``theta_s``
     - Surface stretching control parameter
   * - ``theta_b``
     - Bottom stretching control parameter
   * - ``hc``
     - Critical depth controlling transition between surface levels and bottom-following layers (should be < ``hmin`` if ``Vtransform = 1``)
   * - ``N``
     - Number of vertical levels
   * - ``vtransform``
     - Type of transformation (1 = old; 2 = new), linked to ``NEW_S_COORD``
   * - ``hmin``
     - Minimum model depth to avoid dry cells (e.g., 150 m at low resolution)
   * - ``hmax_coast``
     - Maximum depth allowed under the land-sea mask (e.g., to preserve shelf breaks)
   * - ``hmax``
     - Maximum model depth
   * - ``rtarget``
     - Max slope parameter (Beckmann & Haidvogel criterion, keep ≤ 0.2)
   * - ``n_filter_deep_topo``
     - Number of Hanning filter passes for deep topography smoothing
   * - ``n_filter_final``
     - Final number of Hanning filter passes to eliminate residual noise

---

How to Use the Widget
=====================

First of all, load the dependencies by launching the first cell containing Python code:

.. figure:: figures/sigma_levels_visu/dependencies.png

Sigma Levels Visualization – Example with Flat Bathymetry
----------------------------------------------------------
Launch the first and only cell of this section to see the sigma levels applied to a flat bathymetry with a flat surface (``zeta = 0``).

.. figure:: figures/sigma_levels_visu/flat_bathy_widget.png

Please refers to the next section, from step 3 to the end to get the tips concerning the buttons/sliders to modify your sigma levels dsitribution.

Sigma Levels Visualization from a CROCO Grid
---------------------------------------------

.. note::
   This widget can be useful for debugging calculation crashes (e.g., ``VMAX = INFINITY``), as you can manually enter the coordinates where you want to center your profile.

**Step 1:** Manually enter the path to the CROCO grid you want to check to initialize the ``SigmaVisualizer`` class object, then launch the Jupyter cell.

**Step 2:** Once the widget interface has appeared:
- Click on the map to choose the center of the bathymetric profile you want to smooth/check.
- You can also enter the coordinates manually in the buttons/sliders section.

.. figure:: figures/sigma_levels_visu/map_2D.png

The bathymetry is plotted with a colorbar to help you choose zones of interest.  
The coastline is represented by a continuous black line, and the CROCO grid mask is shown as hatched areas.

**Step 3:** Under the 2D map you'll find various buttons/sliders to:
- **Select the profile**:  
  The center of the studied profile is defined by clicking on the map or entering coordinates in the *Index* section.  
  Choose vertical or horizontal profile orientation.  
  Adjust the length of the profile with the *Number of grid points* slider and see its length update on the map.
- **Set sigma parameters**:  
  Choose ``Vtransform`` (1 or 2) and adjust ``theta_s``, ``theta_b``, and ``hc``.  
  Set the number of sigma levels (``N``).
- **Apply smoothing**:  
  The default method is ``lsmooth`` (same as in ``croco_pytools``).  
  It is applied to the global grid, then the profile is extracted.  
  For each profile cell, the maximum ``rfact`` between vertical and horizontal is retained.  
  If the ``rmax`` criterion of 0.2 is not met, a red warning appears on the figure.

  figure:: figures/sigma_levels_visu/widgets_box.png

**Step 4:** Compare with smoothing from the input CROCO grid file:  
The **"Show CROCO Grid Profile"** button allows plotting the raw bathymetry versus the smoothed one from CROCO grid pre-processing.

**Step 5:** Reading the plots:
- The **red dashed curve**: position of the red marker on the map (center of the profile).
- **Gray dotted curve**: raw bathymetry.
- **Black dashed curve**: smoothed bathymetry.
- **Continuous blue lines**: sigma levels.

.. figure:: figures/sigma_levels_visu/profiles_plot.png


