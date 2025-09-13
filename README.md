Welcome to MuDyPy's documentation!
==================================

MuDyPy is a python package that lets you describe a multi-body problem: solids, links, kinematic constraints. It automatically equates the problem, assigning the degrees of freedom of the solids to the rows and columns of the matrices and vectors it creates.

It solves the following problems: 
* Static solution (stationary)
* Time simulation
* Eigenvalue calculation
* Kalman filter identification.


Quick start
===========

Download the **MuDyPy** package, for example in "C:\MuDyPy".

Create a new Python environment, for example, with anaconda powershell prompt :

```powershell
conda create --name mbd python=3.13
conda activate mbd
```

Go to the root of the **MuDyPy** folder, to install it :

```powershell
cd C:\MuDyPy
pip install --editable .
```

Then, compile the documentation in html from the "doc" folder

```powershell
cd doc
make html
```
