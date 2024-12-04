Installation
============

Anaconda
--------

Install Anaconda : https://www.anaconda.com/download. Then, from the **Anaconda Powershell Prompt**

.. code-block::

	# Update conda
	conda update conda 
	   
	# Update all packages
	conda update --all 
	   
	# Create a new environment named py3.9 by enforcing the Python version to be used
	conda create --name py3.9 python=3.9 

	# Activate this new environment
	conda activate py3.9 
	
	# Install some packages on the active environment	
	# Classical ones
	conda install imageio
	conda install imagecodecs
	conda install numpy
	conda install scipy
	conda install matplotlib
	conda install spyder-kernels
	conda install -c conda-forge imageio-ffmpeg
	
	# Less classical ones
	conda install -c conda-forge pyvista	# 3D visualization
	conda install -c conda-forge opencv	# image processing
	conda install -c conda-forge kivy	# GUI
	conda install pylint 			# Diagramme UML avec Pyreverse
	conda install graphviz 			# Diagramme UML avec Pyreverse
	conda install anaconda::graphviz
	
	# For sphinx documentation
	conda install conda-forge::sphinx_rtd_theme
	conda install conda-forge::sphinx-book-theme
	
	# Update them
	conda update --all

Spyder
------

From **Spyder**, set the environment to be used at this location :

Tools > Preferences > Python interpreter > Use the following Python interpreter :
C:/Users/???/AppData/Local/anaconda3/envs/???/python.exe

MuDyPy
------

Download the **MuDyPy** pakage and unzip it in a folder named, let say *C:\\MuDyPy*. Then from the **Anaconda Powershell Prompt** :

.. code-block::

	# pip install of the package with :
	# -e ==> editable
	# --no-deps ==> no installation of dependent packages
	# . ==> in the current folder
	(base) conda activate py3.9
	(py3.9) cd "C:\MuDyPy"
	(py3.9) C:\MuDyPy> pip install --no-deps -e .

UML diagram with Pyreverse
--------------------------

From the **Anaconda Powershell Prompt** :

.. code-block::

	# Install of pyreverse in the py3.9 environment
	conda activate py3.9
	conda install pylint
	conda install graphviz

	# Pyreverse options
	pyreverse -h

	# Pyreverse usage
	pyreverse "C:\MuDyPy\multicorps" -d "C:\MuDyPy\aide" -f 'ALL' -my -o png --colorized -p 0_tout

	pyreverse "C:\MuDyPy\multicorps" -d "C:\MuDyPy\aide" -f 'ALL' -my -o png --colorized -c multicorps.multibody2D._interaction2D.SpringDashpot -p 1_ressort