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
	# 3D visualization
	(mbd) PS C:\> conda install conda-forge::pyvista
	# Sphinx environment for documentation
	(mbd) PS C:\> conda install conda-forge::sphinx_rtd_theme 
	# Including markdown files in sphinx documentation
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

	# Check the existing branches local and distant
	git branch -a -v
	
	# Move on a branch called "master"
	git checkout master
	
	# Delete a branch called "franck", requires to be on another branch
	git branch -d franck  # "-d" = secured but "-D" = forced
	
	# Create a branch called "franck" starting from master and move on it
	git checkout master
	git checkout -b franck
	# Create a branch called "franck" starting from a specific commit
	git checkout -b franck abc123
	
	
	# Check the existing remote repository
	git remote -v
	
	# Add a remote repository called gogs
	git add remote gogs https://gogs.supmeca.fr:3000/renaudf/MuDyPy.git
	
	# Remove a remote repository called origin
	git remote remove origin
	
	# Push the repo from local to distant
	git push gogs franck
	
	# After dealing with a pull request on gogs in order 
	# to merge the distant gogs/franck to the distant gogs/master
	# Pull the repo form distant to local
	git pull gogs master # or "git pull gogs franck"