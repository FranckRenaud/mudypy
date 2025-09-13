.. _sec:mudypy:interaction:

Interaction
===========

An interaction is linking some solids and their frames either by a constitutive equation or by a kinematic contraint. They are defined by the knowledge of the key ``tag_S`` of the solid dictionary in the model and by the knowledge of the key ``tag_F`` of the frame dictionary in the solid. 

An interaction is either defined in 2D or in 3D but thanks to the abstract class :py:class:`mudypy.interaction.Interaction` all **MuDyPy**'s interactions have the same general composition. It is the parent class for 2D and 3D interaction classes.

Properties
----------

In concrete classes the name of the properties may vary :

	+ ``label``, a string, the name of the interaction.
	+ ``n_c``, a scalar, the number of contraints equations added by this interaction
	+ ``n_sv``, a scalar, the number of state variables added by this interaction
	+ ``const_law``, a list of constitutive equation
	+ ``tag_S``, the list of all solid tags involved in the interaction
	+ ``tag_F``, the list of all frame tags involved in the interaction
	+ ``ind_qs`` and ``ind_dqs``, two lists of vectors defining the indices corresponding to the solids states in the global matrices of the model. ``ind_qs`` and ``ind_dqs`` are given to the interaction instance by the solids involved in the interaction

Methods
-------

Matrix construction
^^^^^^^^^^^^^^^^^^^

	+ :py:meth:`~mudypy.interaction.Interaction._build` : initialize some properties once the list of solids is frozen just before simulating the model.

Simulation
^^^^^^^^^^

	+ :py:meth:`~mudypy.interaction.Interaction.fun` : add some terms to the matrices and vectors during the transient simulations.
	
	+ :py:meth:`~mudypy.interaction.Interaction.fun_post` : add some terms to the matrices and vectors during the transient simulations postprocessing.
	
	+ :py:meth:`~mudypy.interaction.Interaction.jac` : add some terms to the jacobian matrices.


Inspection
^^^^^^^^^^

	+ :py:meth:`~mudypy.interaction.Interaction.__repr__`

	+ :py:meth:`~mudypy.interaction.Interaction._properties`

	+ :py:meth:`~mudypy.interaction.Interaction.properties`

	+ :py:meth:`~mudypy.interaction.Interaction.methods`
	

Display
^^^^^^^

	+ :py:meth:`~mudypy.interaction.Interaction.draw`


Miscellaneous
^^^^^^^^^^^^^

	+ :py:meth:`~mudypy.interaction.Interaction.copy`