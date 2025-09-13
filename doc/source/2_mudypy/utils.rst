Utils classes
=============

These utils classes are defined in the module :py:mod:`mudypy.utils`.

``Struct`` class
----------------

The class :py:class:`~mudypy.utils.Struct` is the most simple class ever. It is empty and allow the user to add any useful property.

It is used as for property ``info`` in the class :py:class:`mudypy.model.Model`.

``Matrices`` class
------------------

The class :py:class:`~mudypy.utils.Matrices` allow to store any ``Numpy`` array. 

It has a :py:meth:`~mudypy.utils.Matrices.copy` method that returns a deep copy of the instance. 

It is used as for the property ``_matrices`` in model classes such as the abstract class :py:class:`mudypy.model.Model`.


``Param_Baumgarte`` class
-------------------------

The class :py:class:`~mudypy.utils.Param_Baumgarte` allow to store store Baumgarte's parameters :math:`\omega_0` and :math:`\xi`. 

It has a :py:meth:`~mudypy.utils.Param_Baumgarte.build` method that computes intermediate variables :math:`2\xi\omega_0` and :math:`\omega_0^2`.

It is used as a property in the class :py:class:`mudypy.utils.Param` (see also :numref:`sec:mudypy:utils:param`)

``Param_Newmark`` class
-----------------------

The class :py:class:`~mudypy.utils.Param_Newmark` allow to store store Newmark's parameters :math:`\gamma` and :math:`\beta`. 

It has a :py:meth:`~mudypy.utils.Param_Newmark.build` method that computes intermediate variables :math:`\gamma'` and :math:`\beta'` that depend on the used time step :math:`dt` such as :math:`\gamma' = \frac{\gamma}{\beta \ dt}` and :math:`\beta' = \frac{1}{\beta \ dt^2}`.

It is used as a property in the class :py:class:`mudypy.utils.Param` (see also :numref:`sec:mudypy:utils:param`)


.. _sec:mudypy:utils:param:

``Param class``
---------------

The class :py:class:`~mudypy.utils.Param` allow to store the gravity constant and Newmark and Baumgarte's parameters. 

It has a :py:meth:`~mudypy.utils.Param.build` method that computes intermediate variables by calling the ``build()`` methods of ``Param_Newmark`` and ``Param_Baumgarte`` classes.

It is used for the property ``param`` in model classes such as the abstract class :py:class:`mudypy.model.Model`.