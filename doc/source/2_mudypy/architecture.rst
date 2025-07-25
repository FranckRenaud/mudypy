Architecture of MuDyPy
======================

Project tree
------------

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

Package tree
------------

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
		|   +-- _model3D.py            # Classes: Model and Result
		|   +-- _constitutivelaw3D.py  # ???
		|   +-- _interaction3D.py      # Factory of interactions
		|   +-- _interaction3D\        # All interactions classes are here
		|       |
		|       +-- __init__.py        #
		|       +-- _Bushing.py        # Bushing interaction classes
		|       +-- _Hinge.py          # Hinge joint interaction classes
		|       +-- Spherical.py       # Spherical interaction classes
		|       +-- ...                # More interactions classes

General behavior
----------------

In a multibody system, there are numerous mathematical entities such as mass matrices, stiffness matrices, damping matrices, Jacobian matrices, force vectors , kinematic constraints giving rise to Lagrange multipliers. The creation of these entities is often very complicated and error-prone. It is difficult, for example, to know where to add a term in the global matrices based solely on knowledge of the degrees of freedom of the solids involved in an interaction.

In **MuDyPy**, everything is done so that the user doesn't have to deal with this burden. The link between the degrees of freedom of the solids and the row and column indices of all matrices is automatically established. This is done just before simulations because we want to ensure that adding a new solid or a new interaction will not change the ordering of indices. This is achieved by:

	+ Storing solids and interactions in dictionaries in model classes.
	+ Naming solids and interactions instead of numbering them. Thus we refer to them with their dictionary key and we call this key a ``tag``. They also have ``label`` which is a longer string used for display. This way, removing a solid do not change its ``tag``.
	+ Assigning matrices indices to degrees of freedom at the last moment by :
	
		+ Looping over the solids to assign them one indice per degree of freedom
		
		+ Looping over the interactions to assign them the matrix indices by the knowledge of the solids involved in each interaction
