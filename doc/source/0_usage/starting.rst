Starting with MuDyPy
====================

**MuDyPy**'s philosophy
-----------------------

**MuDyPy** allows users to describe a multibody system from a mechanical engineer's perspective. It never requires users to provide a mathematical description. To do this, you will need to: 

	+ Define the position of the mechanism's sketch points to facilitate model construction (solid, reference frame, connection, etc.)
	
	+ Declare solids by giving them a name
	
	+ Declare local reference frames attached to solids, giving them a name as well
	
	+ Declare interactions between the reference frames of solids based solely on their names
	
	+ Simulate your model: static, temporal, etc.
	
	+ View the results

**MuDyPy** is designed to simplify the user's life. In a multibody system, there are numerous mathematical entities such as mass matrices, stiffness matrices, damping matrices, Jacobian matrices, force vectors, kinematic constraints giving rise to Lagrange multipliers. The creation of these entities is often very complicated and error-prone. It is difficult, for example, to know where to add a term in the global matrices based solely on knowledge of the degrees of freedom of the solids involved in an interaction. In **MuDyPy**, everything is done so that the user doesn't have to deal with this burden. 

Your fisrt **MuDyPy**'s model
-----------------------------

