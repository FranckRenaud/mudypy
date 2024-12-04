Matrix formulation
==================

Dynamic equations :

.. math::

	\left[
		\begin{array}{cc}
			\mat{A} & \mat{C}^t \\
			\mat{C} & \mat{0}
		\end{array}
	\right]
	\left\{
		\begin{array}{c}
			\vect{\ddot q} \\
			\vect{\lambda}
		\end{array}
	\right\}
	=
	\left\{
		\begin{array}{c}
			\vect{B} \\
			\vect{D}
		\end{array}
	\right\}

:math:`\vect{\ddot q}` : second derivation of state vector.

:math:`\vect{\lambda}` : Lagrange multiplier.

.. math::

	\left[ \frac{\partial \vect{B}}{\partial \vect{q}} , \frac{\partial \vect{B}}{\partial \vect{\dot q}} \right]
	
.. math::

	\mat{A}_q = \left[ \frac{\partial \mat{C}^t \vect{\lambda}}{\partial \vect{q}} , \mat{0} \right]	
	
.. math::

	\mat{C}_q = \left[ \frac{\partial \mat{C} \vect{\ddot q}}{\partial \vect{q}} , \mat{0} \right]
	

.. math::

	\mat{D}_q = \left[ \frac{\partial \vect{D} \vect{\ddot q}}{\partial \vect{q}} , \frac{\partial \vect{D} \vect{\ddot q}}{\partial \vect{\dot q}} \right]


operateur à la con
------------------

.. math::

	\mat{\chi}_q\left(\vect{x}, \vect{y}\right) = \left[\begin{array}{cc}
		4\vect{x}^t.\vect{y} & 2\vect{y} \wedge \vect{x} \\[2ex]
		2\vect{x} \wedge \vect{y} & 2\vect{x}.\vect{y}^t + 2\vect{y}.\vect{x}^t
	\end{array}\right]
