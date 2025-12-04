Architecture of MuDyPy
======================

Project tree
------------

The project **MuDyPy** has the following tree structure with a folder for its documentation, a folder of advanced examples and a folder for the Python source code: ::

	project\                    # The project root folder
	|
	+-- doc\                    # The documentation folder 
	|   |
	|   +-- source\             # Documentation source .rst files 
	|   |   |
	|   |   +--...
	|   |
	|   +-- build\              # Compiled documentation : html, pdf, ...
	|   |   |
	|   |   +-- html\
	|   |   |   |
	|   |   |   +-- index.html  # The file to open the documentation 
	|   |   |   +-- ...
	|   |
	|   +-- Makefile            # Compilation options
	|   +-- make.bat            # The file to launch from a command line 
	|                           # to compile the documentation
	| 
	+-- examples\               # Advanced examples of MuDyPy's usage
	|   |
	|   +-- ...
	| 
	+-- src\                    # Python source code folder
	|   |
	|   +-- mudypy\             # MuDyPy's source code folder
	|   |   |
	|   |   +-- ...
	| 
	+-- .gitignore              # Options for git versioning
	+-- pyproject.toml          # MuDyPy's Configuration file
	+-- README.md               # Short description of the project

**MuDyPy**'s package tree
-------------------------

**MuDyPy** can handle both 2D and 3D cases. The associated classes are therefore grouped together in two different modules: **in2d** and **in3d**. It is important that the names of properties and methods be identical in both cases, as well as the way in which methods are called. This is achieved by means of abstract classes. Thus the **MuDyPy**'s package has the following tree structure: ::

	project\src\mudypy\           # Root folder 
	|  
	+-- in2d\                     # 2D case folder
	|   |
	|   +-- interaction2D\        # All interactions classes are here
	|   |   |
	|   |   +-- __init__.py       # Abstract class: Interaction
	|   |   +-- Bushing.py        # Bushing interaction classes
	|   |   +-- HingeJoint.py     # Hinge joint interaction classes
	|   |   +-- SpringDashpot.py  # Spring/dashpot interaction classes
	|   |   +-- ...               # More interactions classes
	|   |
	|   +-- __init__.py           # Loads some classes
	|   +-- constitutiveLaw2D.py  # ConstitutiveLaw class
	|   +-- frame2D.py            # Class for the frames
	|   +-- interaction2D.py      # Factory of interactions
	|   +-- model2D.py            # Model class
	|   +-- result2D.py           # Result class
	|   +-- solid2D.py            # Solid class
	|   +-- utils2D.py            # Useful functions : rotation, ...
	|
	+-- in3d\                     # 3D case folder
	|   |
	|   +-- interaction3D\        # All interactions classes are here
	|   |   |
	|   |   +-- __init__.py       #
	|   |   +-- Bushing.py        # Bushing interaction classes
	|   |   +-- Hinge.py          # Hinge joint interaction classes
	|   |   +-- Spherical.py      # Spherical interaction classes
	|   |   +-- ...               # More interactions classes
	|   |
	|   +-- __init__.py           # Loads some classes
	|   +-- constitutiveLaw3D.py  # ConstitutiveLaw class
	|   +-- frame3D.py            # Class for the frames
	|   +-- interaction3D.py      # Factory of interactions
	|   +-- model3D.py            # Model class
	|   +-- result3D.py           # Result class
	|   +-- solid3D.py            # Solid class
	|   +-- utils3D.py            # Useful functions : quaternion, ...
	|
	+-- __init__.py
	+-- constitutiveLaw.py        # ConstitutiveLaw abstract class
	+-- frame.py                  # Class for the frames
	+-- geometric_elements.py     # Classes for display and animation
	+-- interaction.py            # Interaction abstract class
	+-- model.py                  # Model abstract class
	+-- result.py                 # Result abstract class
	+-- solid.py                  # Solid abstract class
	+-- utils.py                  # 


General behavior
----------------

**MuDyPy** allows users to describe a multibody system from a mechanical engineer’s perspective. It never requires users to provide a mathematical description. The link between the degrees of freedom of the solids and the row and column indices of all matrices is automatically established. This is done at the last moment, just before calculations because we want to ensure that adding a new solid or a new interaction will not change the ordering of indices. This is achieved by:

	+ Storing solids and interactions in dictionaries in model classes.
	
	+ Naming solids and interactions instead of numbering them. Thus we refer to them with their dictionary key and we call this key a ``tag``. Solids and interactions also have a ``label`` which is a string used for display. This way, removing a solid does not change its ``tag``.
	
	+ Assigning matrices indices to degrees of freedom at the last moment by :
	
		+ Looping over the solids to assign them one indice per degree of freedom
		
		+ Looping over the interactions to assign them the matrix indices by the knowledge of the solids involved in each interaction

Moreover, the task of matrix assembly is delegated to solids and interactions during calculation. Indeed these objects calculate sub-matrices (mass, stiffness, ...) and store the indices enabling these sub-matrices to be robustly assembled in the global matrices.
