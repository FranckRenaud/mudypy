.. MuDyPy documentation master file, created by
   sphinx-quickstart on Tue Nov 26 10:24:26 2024.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

Welcome to MuDyPy's documentation!
==================================

MuDyPy is a python package that lets you describe a multi-body problem: solids, links, kinematic constraints. It automatically equates the problem, assigning the degrees of freedom of the solids to the rows and columns of the matrices and vectors it creates.

It solves the following problems: 

	* Static solution (stationary)
	* Time simulation
	* Eigenvalue calculation
	* Kalman filter identification.

The current version is |version|.

.. toctree::
   :maxdepth: 2
   :caption: Contents:
   :numbered:

   0_usage
   1_tutorials
   2_mudypy
   3_theory
   4_api
   5_vtk_pyvista

Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
