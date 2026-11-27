Welcome to MuDyPy
=================

MuDyPy is a python package that lets you describe a multi-body problem: solids, links, kinematic constraints. It automatically equates the problem, assigning the degrees of freedom of the solids to the rows and columns of the matrices and vectors it creates.

It solves the following problems: 
* Static solution (stationary)
* Time simulation
* Eigenvalue calculation
* Kalman filter identification.


Quick install
=============

Download the **MuDyPy** package, for example in "C:\MuDyPy", and install it:

```powershell
cd C:\MuDyPy
pip install --editable .
```

Then, compile the documentation in .html from the "doc" folder:

```powershell
cd doc
make html
```

Sometimes the above command does not work, use instead:
```powershell
cd doc
.\make html
```

Once compiled, the documentation of MuDyPy can be found by opening the file C:\MuDyPy\doc\build\html\index.html
