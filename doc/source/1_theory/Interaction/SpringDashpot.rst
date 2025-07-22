SpringDashpot
=============

La liaison SpringDashpot fait intervenir 2 corps et est défini par l'action distante d'un ressort de raideur :math:`k` et d'un amortisseur d'amortissement :math:`c`.

L'expression des efforts est donnée par :

.. math::

	\vect{F} = \left(k\left( \left|\vect{AB}\right| - L_0 \right) + c\left( \vect{\dot {AB}}\vect{u} \right) + F_0 \right)\vect{u}

On pose :

.. math::

	\vect{u} = \frac{\vect{AB}}{\left| \vect{AB} \right|}

Pour simplifier les expressions, les termes :math:`k'\left( \left| \vect{AB} \right| \right)` et :math:`c'\left( \vect{\dot {AB}}^t\vect{u} \right)` sont remplacé par :math:`k'` et :math:`c'`.

.. _SpringDashpot_1sFix_TH:

SpringDashpot entre 1 solide et le galiléen
-------------------------------------------

L'API découlant de l'intération est donnée :ref:`ici <SpringDashpot_1sFix>`.

On défini l'élongation et sa variation par l'expression suivante : 

.. math::

	\left\{\begin{array}{lll}
	\vect{AB} =& \vect{x}_1 - \vect{x}_0 + (2p_{10}^2 - 1) \vect{G_1B}|_1 & + \mat{\chi}_0\left(\vect{p}_1, \vect{G_1B}|_1\right)\vect{p}_1 \\[2ex]
	\vect{\dot {AB}} =& \vect{\dot x}_1 & + \mat{\chi}_1\left(\vect{p}_1, \vect{G_1B}|_1\right)\vect{\dot p}_1 \\[2ex]
	\frac{\partial\vect{AB}}{\partial\vect{q}_1} =& \left[ \begin{array}{c|c} \mat{I}_3 & \mat{\chi}_1\left( \vect{p}_1, \vect{G_1B}|_1 \right) \end{array}\right] \\[2ex]
	\frac{\partial\vect{\dot {AB}}}{\partial\vect{q}_1} =& \left[ \begin{array}{c|c} \mat{0}_3 & \mat{\chi}_1\left( \vect{\dot p}_1, \vect{G_1B}|_1 \right) \end{array}\right]
	\end{array}\right.

Expression de l'effort en fonction du vecteur d'état :

.. math::

	\vect{F} = \left(k\left( \left|\vect{AB}\right| - L_0 \right) + c\left( \vect{\dot {AB}}^t\vect{u} \right) + F_0 \right)\vect{u}

La jacobienne de l'effort par rapport au vecteur d'état est de la forme : 

.. math::

	\mat{F}_q = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\frac{\partial\vect{F}}{\partial\vect{q}_1} = 
	\left(
		k'\vect{u}\vect{u}^t + \frac{1}{\left|\vect{AB}\right|}\left( c'\vect{u}\vect{\dot {AB}}^t + \left|\vect{F}\right|\mat{I} \right)
		\left( \mat{I} - \vect{u}\vect{u}^t\right)
	\right)\frac{\partial\vect{AB}}{\partial\vect{q}_1}
	+
	c'\vect{u}\vect{u}^t\frac{\partial\vect{\dot {AB}}}{\partial\vect{q}_1}
	

La jacobienne de l'effort par rapport à la dérivé du vecteur d'état est de la forme : 

.. math::

	\mat{F}_{\dot q} = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{\dot q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\frac{\partial\vect{F}}{\partial\vect{\dot q}_1} = 
	c'\vect{u}\vect{u}^t\frac{\partial\vect{AB}}{\partial\vect{q}_1}

.. _SpringDashpot_2s_TH:
   
SpringDashpot entre 2 solides
-----------------------------

L'API découlant de l'intération est donnée :ref:`ici <SpringDashpot_2s>`.

On défini l'élongation et sa variation par l'expression suivante : 

.. math::

	\left\{\begin{array}{llll}
	\vect{AB} =& \vect{x}_2 - \vect{x}_1 + (2p_{20}^2 - 1)\vect{G_2B}|_2 & + \mat{\chi}_0\left(\vect{p}_2, \vect{G_2B}|_2\right)\vect{p}_2  - (2p_{10}^2 - 1)\vect{G_1A}|_1 & - \mat{\chi}_0\left(\vect{p}_1, \vect{G_1A}|_1\right)\vect{p}_1 \\[2ex]
	\vect{\dot {AB}} =& \vect{\dot x}_2 - \vect{\dot x}_1 & + \mat{\chi}_1\left(\vect{p}_2, \vect{G_2B}|_2\right)\vect{\dot p}_1  & - \mat{\chi}_1\left(\vect{p}_1, \vect{G_1A}|_1\right)\vect{\dot p}_1 \\[4ex]
	\frac{\partial\vect{AB}}{\partial\vect{q}_1} =& - \left[ \begin{array}{c|c} \mat{I}_3 & \mat{\chi}_1\left( \vect{p}_1, \vect{G_1A}|_1 \right) \end{array}\right] & ,\qquad
	\frac{\partial\vect{AB}}{\partial\vect{q}_2} = \left[ \begin{array}{c|c} \mat{I}_3 & \mat{\chi}_1\left( \vect{p}_2, \vect{G_2B}|_2 \right) \end{array}\right] \\[2ex]
	\frac{\partial\vect{\dot {AB}}}{\partial\vect{q}_1} =& - \left[ \begin{array}{c|c} \mat{0}_3 & \mat{\chi}_1\left( \vect{\dot p}_1, \vect{G_1A}|_1 \right) \end{array}\right] & ,\qquad
	\frac{\partial\vect{\dot {AB}}}{\partial\vect{q}_2} = \left[ \begin{array}{c|c} \mat{0}_3 & \mat{\chi}_1\left( \vect{\dot p}_2, \vect{G_2B}|_2 \right) \end{array}\right]
	\end{array}\right.

Expression de l'effort en fonction du vecteur d'état :

.. math::

	\vect{F} = \left(k\left( \left|\vect{AB}\right| - L_0 \right) + c\left( \vect{\dot {AB}}^t\vect{u} \right) + F_0 \right)\vect{u}

La jacobienne de l'effort par rapport au vecteur d'état est de la forme : 

.. math::

	\mat{F}_q = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\left\{\begin{array}{ll}
	\frac{\partial\vect{F}}{\partial\vect{q}_1} = &
	\left(
		k'\vect{u}\vect{u}^t + \frac{1}{\left|\vect{AB}\right|}\left( c'\vect{u}\vect{\dot {AB}}^t + \left|\vect{F}\right|\mat{I} \right)
		\left( \mat{I} - \vect{u}\vect{u}^t\right)
	\right)\frac{\partial\vect{AB}}{\partial\vect{q}_1}
	+ c'\vect{u}\vect{u}^t\frac{\partial\vect{\dot {AB}}}{\partial\vect{q}_1} \\[2ex]
	\frac{\partial\vect{F}}{\partial\vect{q}_2} = &
	\left(
		k'\vect{u}\vect{u}^t + \frac{1}{\left|\vect{AB}\right|}\left( c'\vect{u}\vect{\dot {AB}}^t + \left|\vect{F}\right|\mat{I} \right)
		\left( \mat{I} - \vect{u}\vect{u}^t\right)
	\right)\frac{\partial\vect{AB}}{\partial\vect{q}_2}
	+ c'\vect{u}\vect{u}^t\frac{\partial\vect{\dot {AB}}}{\partial\vect{q}_2}
	\end{array}\right.
	

La jacobienne de l'effort par rapport à la dérivé du vecteur d'état est de la forme : 

.. math::

	\mat{F}_{\dot q} = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{\dot q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\left\{\begin{array}{ll}
	\frac{\partial\vect{F}}{\partial\vect{\dot q}_1} = &
	c'\vect{u}\vect{u}^t\frac{\partial\vect{AB}}{\partial\vect{q}_1}\\[2ex]
	\frac{\partial\vect{F}}{\partial\vect{\dot q}_2} = &
	c'\vect{u}\vect{u}^t\frac{\partial\vect{AB}}{\partial\vect{q}_2}
	\end{array}\right.