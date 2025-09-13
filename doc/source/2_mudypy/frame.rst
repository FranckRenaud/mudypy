.. _sec:mudypy:frame:

Frames
======

A frame defines a position and an orientation with respect to a mother frame. The mother of all **MuDyPy**'s frame is the galilean frame which is never instanciated. A frame is either in 2D or in 3D but thanks to the abstract class :py:class:`mudypy.frame.Frame` all **MuDyPy**'s frames have the same general composition.

Properties
----------

In concrete classes the name of the properties may vary :

	+ ``label``, a string, the name of the frame
	+ ``position``, a vector, the position of the frame with respect to a mother frame.
	+ ``orientation``, a scalar (in 2D) or a vector (in 3D), the orientation of the frame with respect to a mother frame.

Methods
-------

Inspection
^^^^^^^^^^

	+ :py:meth:`~mudypy.model.Model.__repr__`

Miscellaneous
^^^^^^^^^^^^^

	+ :py:meth:`~mudypy.solid.Solid.copy`
