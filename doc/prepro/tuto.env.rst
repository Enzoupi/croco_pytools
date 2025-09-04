Install the environnement
--------------------------

**croco_pytools/prepro** is a python toolbox for pre-processing CROCO input files. 

It uses several python packages (see ``env/environment_tools.yml``), as well as some Fortran scripts 
which have been interfaced with python through `f2py <https://numpy.org/doc/stable/f2py/>`_ and must therefore be compiled. 
The Fortran compilers are included in the python environment. 

You just have to follow the two following step to install the whole toolbox:

* Install the python environment
* Compile the Fortran dependencies

Install the ``croco_pyenv`` environment 
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Use your favorite python environment manager (e.g. conda, mamba, micromamba) to install the ``croco_pyenv`` 
with the provided ``environment_tools.yml`` file (here the example is given with micromamba, but you can use any other python environment manager):
::

    micromamba create -f env/environment_tools.yml

Activate the environment: 
::

    micromamba activate croco_pyenv

.. note:: 
  
  You will have to activate the ``croco_pyenv`` environment each time you need to use the ``croco_pytools/prepro`` scripts!


Compile Fortran dependencies
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Activate your python environment:
::

    micromamba activate croco_pyenv


Launch the Fortran routines compilation:
::

    cd Modules/tools_fort_routines
    make clean
    make

If successfull you should now have this file in ``Modules``:
::

    toolsf.cpython-39-x86_64-linux-gnu.so


Notes on common errors
^^^^^^^^^^^^^^^^^^^^^^^

You might face some errors while trying to compile fortran tools. 
Here is a list of what have been already encountered by some users and 
the associated solution.

* ifort can raise wn error while compiling. In ``Modules/tools_fort_routines/Makedefs`` try to add 
  ``--fcompiler=intelem`` in ``FFLAGS``.

* ImportError means you have missing librairies. In your terminal do ``nf-config 
  --flibs`` and check that you have ``-lnetcdff -lnetcdf``. 

