Architecture of MuDyPy's code
=============================

The project has the following tree structure with its documentation, a folder of advanced examples and the Python source code: ::

	project            # The project root folder
	|
	+--doc             # The documentation folder 
	|  |
	|  +--source       # It contains all .rst files required to compile the documentation
	|  |  |
	|  |  +--...
	|  |
	|  +--build        # It contains the compiled documentation either in .html, .pdf; .epub, ...
	|  |  |
	|  |  +--html
	|  |  |  |
	|  |  |  +--index.html    # The file to launch to open the documentation 
	|  |  |  +--...
	|  |
	|  +--Makefile     # Definition of compilation options
	|  +--make.bat     # The file to launch from a command line to compile the documentation  
	|
	+--examples        # It contains some advanced examples of MuDyPy's usage
	|  |
	|  +--...
	|
	+--src             # It contains the Python source code folder
	|  |
	|  +--mudypy       # Python source code folder
	|  |  |
	|  |  +--...
	|
	+--.gitignore      # Options for git versioning
	+--pyproject.toml  # The configuration file for packaging the Python code
	+--README.md       # Short description of the project

**MuDyPy** can handle both 2D and 3D cases. The associated classes are therefore grouped together in two different modules: **in2d** and **in3d**. It is important that the names of properties and methods be identical in both cases, as well as the way in which methods are called. This is achieved by means of interface classes. Thus the **MuDyPy**'s package has the following tree structure: ::

    mudypy                      # Root folder 
    |
    +--__init__.py              # The init file of MuDyPy's folder
    +--_model.py                # 
    +--geometric_elements.py    #
    | 
    +--in2d                     # 2D case folder
    |  |
    |  +--__init__.py           # The init file of in2d's folder
    |  +--_utils2D.py           #
    |  +--_solid2D.py           #
    |  +--_multibody2D.py       #
    |  +--_constitutivelaw2D.py #
    |  +--_interaction2D.py     #
    |  +--_interaction2D        #
    |     |
    |     +--__init__.py        # The init file of _interaction2D's folder
    |     +--_Bushing.py        #
    |     +--_HingeJoint.py     #
    |     +--_SpringDashpot.py  #
    |     +--...                # More interactions classes
    |
    +--in3d                     # 3D case folder
    |  |
    |  +--__init__.py           # The init file of in3d's folder
    |  +--_utils3D.py           #
    |  +--_solid3D.py           #
    |  +--_multibody3D.py       #
    |  +--_constitutivelaw3D.py #
    |  +--_interaction3D.py     #
    |  +--_interaction3D        #
    |  |  |
    |  |  +--__init__.py        # The init file of _interaction3D's folder
    |  |  +--_Bushing.py        # 
    |  |  +--_HingeJoint.py     #
    |  |  +--_SpringDashpot.py  #
    |  |  +--...                # More interactions classes