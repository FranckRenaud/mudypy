.. _sec:mudypy:model:

Model
=====

A model is a collection of solids and interactions between these solids. A model is either in 2D or in 3D but thanks to the abstract class :py:class:`mudypy.model.Model` all **MuDyPy**'s models have the same general composition. It is the parent class for 2D and 3D model classes :py:class:`mudypy.in2d.model2D.Model` and :py:class:`mudypy.in3d.model3D.Model`.

Properties
----------

	+ ``solids``, a dictionary of solid class instances inheriting from the abstract class :py:class:`~mudypy.solid.Solid`, see :numref:`sec:mudypy:solid`. The key of the solid dictionary is often given by a variable ``tag_S``.
	+ ``interactions``, a dictionary of interaction class instances inheriting from the abstract class :py:class:`~mudypy.interaction.Interaction`, see :numref:`sec:mudypy:interaction`. The key of the interaction dictionary is often given by a variable ``tag_I``.
	+ ``param``, an instance of the class :py:class:`~mudypy.utils.Param`. It stores the simulations parameters such as Newmark or Baumgarte's parameters.
	+ ``info``, an instance of the class :py:class:`~mudypy.utils.Struct`. It stores the problem dimensions such as the number of solids, constraints and degrees of freedom.
	+ ``is_built``, a boolean. It is true if all indices have been assigned to solids and interactions, this means that the model is ready for simulation. It becomes false if another solid or interaction is added to the model.
	+ ``_matrices``, an instance of the class :py:class:`~mudypy.utils.Matrices`. It contains the global matrices that are updated during calculations.

Methods
-------


Modifying the multibody model
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

	+ :py:meth:`~mudypy.model.Model.add_solid` : add another solid to the model
	
	+ :py:meth:`~mudypy.model.Model.add_frame` : add another frame to an existing solid
	
	+ :py:meth:`~mudypy.model.Model.add_interaction` : add another interaction to the model

Matrix construction
^^^^^^^^^^^^^^^^^^^

The following ones are called just before a calculation in order to affect indices to the solids and interactions dofs and to concatenate the initial conditions of all solids.

	+ :py:meth:`~mudypy.model.Model.build`
	
	+ :py:meth:`~mudypy.model.Model._build_solids`
	
	+ :py:meth:`~mudypy.model.Model._build_interactions`
	
	+ :py:meth:`~mudypy.model.Model._build_initial_conditions`

Simulation
^^^^^^^^^^

For calculating static equilibrium: :py:meth:`~mudypy.model.Model.static`

For eigenvalue analysis: :py:meth:`~mudypy.model.Model.modal`

For initial value problems, using **scipy**:

	+ :py:meth:`~mudypy.model.Model.ivp_solve`
	
	+ :py:meth:`~mudypy.model.Model._odefun` : called during transient simulations to compute the derivative of the state vector
	
	+ :py:meth:`~mudypy.model.Model._odefun_jac` : called to compute the jacobian during a transient simulation
	
	+ :py:meth:`~mudypy.model.Model._odefun_post` : called during postprocessing of a transient simulation
	
	+ :py:meth:`~mudypy.model.Model._ivp_postprocess`

For initial value problems, using the newmark integration algorithm: :py:meth:`~mudypy.model.Model.newmark`

Inspection
^^^^^^^^^^

	+ :py:meth:`~mudypy.model.Model.__repr__`

	+ :py:meth:`~mudypy.model.Model._properties`

	+ :py:meth:`~mudypy.model.Model.properties`

	+ :py:meth:`~mudypy.model.Model.methods`

Display
^^^^^^^

	+ :py:meth:`~mudypy.model.Model.draw`
	
	+ :py:meth:`~mudypy.model.Model.animate_time`

Miscellaneous
^^^^^^^^^^^^^

	+ :py:meth:`~mudypy.model.Model.copy` : create a deep copy of the model
	
	+ :py:meth:`~mudypy.model.Model._result_container` : define the result class to be used
	
	+ :py:meth:`~mudypy.model.Model._extract_sol_int`
