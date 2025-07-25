Classes common to 2D and 3D
===========================

These common classes are defined in the module **mudypy._common.py**

``Struct`` class
----------------

The class :py:class:`mudypy._common.Struct` is the most simple class ever. It is empty and allow the user to add any property he wishes.

It is used as for property ``info`` in the class :py:class:`mudypy._common._Model` (see also :numref:`sec:mudypy:common:_model`).

``Matrices`` class
------------------

The class :py:class:`mudypy._common.Matrices` allow to store any ``Numpy`` array. 

It has a ``copy()`` method that returns a deep copy of the instance. 

It is used as for the property ``_matrices`` in model classes such as the abstract class :py:class:`mudypy._common._Model` (see also :numref:`sec:mudypy:common:_model`) or the classes :py:class:`mudypy.in2d._model2D.Model` and :py:class:`mudypy.in3d._model3D.Model` (see also :numref:`sec:mudypy:model`).


``Param_Baumgarte`` class
-------------------------

The class :py:class:`mudypy._common.Param_Baumgarte` allow to store store Baumgarte's parameters :math:`\omega_0` and :math:`\xi`. 

It has a ``build()`` method that computes intermediate variables :math:`2\xi\omega_0` and :math:`\omega_0^2`.

It is used as a property in the class :py:class:`mudypy._common.Param` (see also :numref:`sec:mudypy:common:param`)

``Param_Newmark`` class
-----------------------

The class :py:class:`mudypy._common.Param_Newmark` allow to store store Newmark's parameters :math:`\gamma` and :math:`\beta`. 

It has a ``build()`` method that computes intermediate variables :math:`\gamma'` and :math:`\beta'` that depend on the used time step :math:`dt` such as :math:`\gamma' = \frac{\gamma}{\beta \ dt}` and :math:`\beta' = \frac{1}{\beta \ dt^2}`.

It is used as a property in the class :py:class:`mudypy._common.Param` (see also :numref:`sec:mudypy:common:param`)


.. _sec:mudypy:common:param:

``Param class``
---------------

The class :py:class:`mudypy._common.Param` allow to store the gravity constant and Newmark and Baumgarte's parameters. 

It has a ``build()`` method that computes intermediate variables by calling the ``build()`` methods of ``Param_Newmark`` and ``Param_Baumgarte`` classes.

It is used for the property ``param`` in model classes such as the abstract class :py:class:`mudypy._common._Model` (see also :numref:`sec:mudypy:common:_model`) or the classes :py:class:`mudypy.in2d._model2D.Model` and :py:class:`mudypy.in3d._model3D.Model` (see also :numref:`sec:mudypy:model`).


.. _sec:mudypy:common:_model:

``_Model`` abstract class
-------------------------

The abstract class :py:class:`mudypy._common._Model` is the parent class for 2D and 3D Model classes :py:class:`mudypy.in2d._model2D.Model` and :py:class:`mudypy.in3d._model3D.Model` (see also :numref:`sec:mudypy:model`).

It has the following main methods : 

   + ``__init__()`` which defines some properties like ``param`` the parameters (Newmark, Baumgarte, ...), ``solids`` a dictionary of solids, ``interactions`` a dictionary of interactions, ``info`` a ``Struct`` instance containing the number of solids, interaction, degrees of freedom and constraints in the model, ``_matrices`` a ``Matrices`` instances for simulation purpose, ...
   + ``copy()`` which allow to create a deep copy of the model;
   + ``build()``, ``_build_solids()``, ``_build_interactions()``, ``_build_initial_conditions()`` which are called just before a simulation in order to affect indices to the solids and interactions dofs and to concatenate the initial conditions of all solids.
   + ``ivp_solve()`` with is used for transient simulation
   + ``static()`` with is used for static simulation
   + ``model()`` with is used for eigenvalue simulation
   + ``newmark()`` with is used for transient simulation with newmark algorithm
   + ``_ivp_postprocess()`` with is used to postprocess transient simulations
   
It has also some abstract methods to be implemented by its children classes:

   + ``add_solid()`` which is meant to add another solid to the model
   + ``add_frame()`` which is meant to add another frame to an existing solid
   + ``add_interaction()`` which is meant to add another interaction to the model
   + ``_odefun()`` which is called during transient simulations to compute the derivative of the state vector
   + ``_odefun_post()`` which is called during postprocessing of a transient simulation
   + ``_odefun_jac()`` which is called to compute the jacobian during a transient simulation
   + ``_result_container()`` which is meant to define the result class to be used


``_Interaction`` abstract class
-------------------------------

The abstract class :py:class:`mudypy._common._Interaction` is the parent class for all classes defining interactions between solids and sometimes involving the galilean frame (see also :numref:`sec:mudypy:interaction`).

It has the following main methods : 

   + ``__init__()`` which defines some properties like the ``label`` of the interaction, ``n_c`` the number of constraint equations, ``tag_S`` the list of involved solids, ...
   + ``_copy()`` which allow to copy some property of the current interaction instance to another already existing one.
   
It has also some abstract methods to be implemented by its children classes:

   + ``_build()`` which is meant to initialize some properties once the list of solids is frozen just before simulating the model.
   + ``fun()`` which is meant to add some terms to the matrices and vectors during the transient simulations.
   + ``fun_post()`` which is meant to add some terms to the matrices and vectors during the transient simulations postprocessing.
   + ``jac()`` which is meant to add some terms to the jacobian matrices.



``_Result`` abstract class
--------------------------
