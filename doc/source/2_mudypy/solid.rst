.. _sec:mudypy:solid:

Solids
======

A solid is a collection of frames. A solid is either in 2D or in 3D but thanks to the abstract class :py:class:`mudypy.solid.Solid` all **MuDyPy**'s solids have the same general composition.

Properties
----------

In concrete classes the name of the properties may vary :

	+ ``label``, a string, the name of the solid.
	+ ``mass``, a scalar, the mass of the solid.
	+ ``inertia``, the inertia of the solid, either a scalar (in 2D) of the diagonal of the inertia matrix (in 3D).
	+ ``frames``, a dictionary of class instances inheriting from the abstract class :py:class:`~mudypy.frame.Frame`, see :numref:`sec:mudypy:frame`. The key of the frame dictionary is often given by a variable ``tag_F``.
	+ ``q_t0``, vector defining the initial state of the solid, its position, orientation, deflection.
	+ ``dq_t0``, vector defining the initial velocity of the solid, the derivative of its position, orientation, deflection.
	+ ``n_dof``, a scalar, the number of degrees of freedom of the solid, i.e. the length of ``q_t0``.
	+ ``ind_q``, vector defining the indices corresponding to the state ``q_t0`` in the global matrices of the model. ``ind_q`` is given to the solid instance by the model class.
	+ ``ind_dq``, vector defining the indices corresponding to the derivative of the state ``dq_t0`` in the global matrices of the model. ``ind_dq`` is given to the solid instance by the model class.


Methods
-------

Modifying the solid
^^^^^^^^^^^^^^^^^^^

	+ :py:meth:`~mudypy.solid.Solid.add_frame`

Matrix construction
^^^^^^^^^^^^^^^^^^^

	+ :py:meth:`~mudypy.solid.Solid.mass`
	
	+ :py:meth:`~mudypy.solid.Solid.weight`

Inspection
^^^^^^^^^^

	+ :py:meth:`~mudypy.solid.Solid.__repr__`

	+ :py:meth:`~mudypy.solid.Solid._properties`

	+ :py:meth:`~mudypy.solid.Solid.properties`

	+ :py:meth:`~mudypy.solid.Solid.methods`

Miscellaneous
^^^^^^^^^^^^^

	+ :py:meth:`~mudypy.solid.Solid.copy`
	