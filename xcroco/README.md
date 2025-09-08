XCROCO
====== 




Installation
=============

Install an appropriate conda-environment:
```
conda env create -f env.yml
```

Install the xcroco project in an editable mode in the conda environment
```
cd croco-tools/xcroco; pip install -e .
```
see also [conda doc](doc/conda.md)

In order to add the environnement to kernels available to jupyter, you need to run:
```
python -m ipykernel install --user --name xcroco --display-name "xcroco"
```


Tutorials:
=========
You can find tutorials in the directory:
. tuto_xcroco.ipynb : several tools/diagnostics available in the library
. tuto_movie.ipynb : a way to make a movie