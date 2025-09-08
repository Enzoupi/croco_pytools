Python tools for CROCO: summary
================================

.. warning:: 

    These tools bring together the methods of several
    users of the CROCO community but do not constitute a definitive toolbox.
    All the features present in croco_tools
    matlab are not available in this version.

    A new, more complete toolbox is being created by the CROCO development team.

**croco_pytools** are available on gitlab: https://gitlab.inria.fr/croco-ocean/croco_pytools

The repository consists of several parts :

* **prepro**: a set of python routines (and embedded fortran tools), to prepare the files
  needed by CROCO for running realistic simulations:
  grid, initial and boundary conditions, atmospheric, tides, and rivers forcings
* **croco_pyvisu**: a vizualisation GUI for CROCO outputs
* **xcroco**: a toolbox for CROCO output analysis based on xarray and xgcm
* **doc**: the associated documentation


A global conda environment is available for the three parts in env.yml file.

You can use your favorite python environment manager (e.g. conda, mamba, micromamba, miniforge) 
to install the environment named ``croco_pyenv`` with this file.

Example with micromamba :

::

    micromamba create -f env.yml
    micromamba activate croco_pyenv

Example with conda :

::

    conda env create -f env.yml
    conda activate croco_pyenv


    