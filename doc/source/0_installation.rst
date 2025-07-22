Installation
============

Anaconda
--------

Install Miniconda : https://www.anaconda.com/download. Then, from the **Anaconda Powershell Prompt**

.. code-block::

	# Update conda
	(base) PS C:\> cd conda update conda 
	   
	# Update all packages
	(base) PS C:\> conda update --all 
	   
	# Create a new environment named "mbd" for "Multi Body Dynamics"
	(base) PS C:\> conda create --name mbd

	# Activate this new environment
	(base) PS C:\> conda activate mbd
	
	# Install some packages on the active environment
	(mbd) PS C:\> conda install numpy scipy matplotlib spyder-kernels
	(mbd) PS C:\> conda install conda-forge::pyvista	  # 3D visualization
	(mbd) PS C:\> conda install conda-forge::sphinx_rtd_theme # Sphinx environment
	(mbd) PS C:\> pip install sphinx_mdinclude


MuDyPy
------

Download the **MuDyPy** pakage and unzip it in a folder named, let say *C:\\MuDyPy*. Then from the **Anaconda Powershell Prompt** :

.. code-block::

	# pip install of the package with :
	# -e ==> editable
	# --no-deps ==> no installation of dependent packages
	# . ==> in the current folder
	(mbd) PS C:\> cd "C:\MuDyPy"
	(mbd) PS C:\MuDyPy\> pip install --no-deps --editable .
	

Spyder
------

From **Spyder**, set the environment to be used at this location :

Tools > Preferences > Python interpreter > Use the following Python interpreter :
C:/Users/???/AppData/Local/anaconda3/envs/mbd/python.exe

Documentation
-------------

To compile the documentation, go to the *C:\\MuDyPy\\doc* folder

.. code-block::

	(mbd) PS C:\MuDyPy\> cd doc
	# Either one of the following command shoule work : make or .\make
	(mbd) PS C:\MuDyPy\doc> make html


UML diagram with Pyreverse
--------------------------

From the **Anaconda Powershell Prompt** :

.. code-block::
	
	# Install of pyreverse
	conda install imageio imagecodecs
	conda install -c conda-forge imageio-ffmpeg
	conda install pylint graphviz # Diagramme UML avec Pyreverse
	conda install anaconda::graphviz

	# Pyreverse options
	pyreverse -h

	# Pyreverse usage from the folder (i.e. *C:\\MuDyPy*)
	pyreverse multicorps -d "C:\MuDyPy\pyreverse" -f 'ALL' -my -o png --colorized -p 0_tout

	pyreverse multicorps -d "C:\MuDyPy\pyreverse" -f 'ALL' -my -o png --colorized -c multicorps.multibody2D._interaction2D.SpringDashpot -p 1_ressort
	


Contributing to MuDyPy project
------------------------------ 

Install Git : https://git-scm.com/


.. code-block::

	git add remote ...