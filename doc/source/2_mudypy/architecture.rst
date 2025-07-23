Architecture of MuDyPy
======================

The project **MuDyPy** has the following tree structure with its documentation, a folder of advanced examples and the Python source code: ::

	project\                    # The project root folder
	|
	+-- doc\                    # The documentation folder 
	|   |
	|   +-- source\             # It contains all .rst files required to compile the documentation
	|   |   |
	|   |   +--...
	|   |
	|   +-- build\              # It contains the compiled documentation either in .html, .pdf, ...
	|   |   |
	|   |   +-- html\
	|   |   |   |
	|   |   |   +-- index.html  # The file to launch to open the documentation 
	|   |   |   +-- ...
	|   |
	|   +-- Makefile            # Definition of compilation options
	|   +-- make.bat            # The file to launch from a command line to compile the documentation  
	| 
	+-- examples\               # It contains some advanced examples of MuDyPy's usage
	|   |
	|   +-- ...
	| 
	+-- src\                    # It contains the Python source code folder
	|   |
	|   +-- mudypy\             # Python source code folder
	|   |   |
	|   |   +-- ...
	| 
	+-- .gitignore              # Options for git versioning
	+-- pyproject.toml          # The configuration file for packaging the Python code
	+-- README.md               # Short description of the project

**MuDyPy** can handle both 2D and 3D cases. The associated classes are therefore grouped together in two different modules: **in2d** and **in3d**. It is important that the names of properties and methods be identical in both cases, as well as the way in which methods are called. This is achieved by means of interface classes. Thus the **MuDyPy**'s package has the following tree structure: ::

    project\src\mudypy\                     # Root folder 
		|
		+-- __init__.py                #
		+-- _common.py                 # Interface classes: _Interaction, _Model and _Result
		|                              # but also common classes: Struct, Matrices,
		|                              # Param_Baumgarte, Param_Newmark and Param
		+-- geometric_elements.py      # Classes for multibody representation and animation
		|  
		+-- in2d\                      # 2D case folder
		|   |
		|   +-- __init__.py            # Loads some classes
		|   +-- _utils2D.py            # Useful functions : rotation, transformation, ...
		|   +-- _solid2D.py            # Classes Frame and Solid
		|   +-- _model2D.py            # Classes: Model and Result
		|   +-- _constitutivelaw2D.py  # ???
		|   +-- _interaction2D.py      # Factory of interactions
		|   +-- _interaction2D\        # All interactions classes are here
		|       |
		|       +-- __init__.py        # Interface class: Interaction
		|       +-- _Bushing.py        # Bushing interaction classes
		|       +-- _HingeJoint.py     # Hinge joint interaction classes
		|       +-- _SpringDashpot.py  # Spring and dashpot interaction classes
		|       +-- ...                # More interactions classes
		|
		+-- in3d\                      # 3D case folder
		|   |
		|   +-- __init__.py            # Loads some classes
		|   +-- _utils3D.py            # Useful functions : quaternion, transformation, ...
		|   +-- _solid3D.py            # Classes ``Frame`` and ``Solid``
		|   +-- _multibody3D.py        # Classes: Model and Result
		|   +-- _constitutivelaw3D.py  # ???
		|   +-- _interaction3D.py      # Factory of interactions
		|   +-- _interaction3D\        # All interactions classes are here
		|       |
		|       +-- __init__.py        #
		|       +-- _Bushing.py        # Bushing interaction classes
		|       +-- _Hinge.py          # Hinge joint interaction classes
		|       +-- Spherical.py       # Spherical interaction classes
		|       +-- ...                # More interactions classes

