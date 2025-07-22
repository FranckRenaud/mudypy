BushingNL
=========

La liaison SpringDashpot fait intervenir 2 corps et est défini par l'action distante d'un ressort de raideur :math:`\vect{k}` et d'un amortisseur d'amortissement :math:`\vect{c}`.
Pour simplifier les expressions, les termes :math:`k'\left( \left| \vect{AB} \right| \right)` et :math:`c'\left( \vect{\dot {AB}}^t\vect{u} \right)` sont remplacé par :math:`\mat{k}'` et :math:`\mat{c}'`.
   
.. _BushingNL_F_1sFix_TH:

Bushing non-linéaire en force entre 1 solide et le galiléen
-----------------------------------------------------------

L'API découlant de l'intération est donnée :ref:`ici <BushingNL_F_1sFix>`.

On défini l'élongation et sa variation par l'expression suivante : 

.. math::

	\left\{\begin{array}{ll}
	\vect{AB} =& \vect{x}_0 - \vect{x}_1 - (2p_{10}^2 - 1)\vect{G_1A}|_1 - \mat{\chi}_0\left(\vect{p}_1, \vect{G_1A}|_1\right)\vect{p}_1 \\[2ex]
	\vect{\dot {AB}} =& - \vect{\dot x}_1 - \mat{\chi}_1\left(\vect{p}_1, \vect{G_1A}|_1\right)\vect{\dot p}_1
	\end{array}\right.

Expression de l'effort en fonction du vecteur d'état :

.. math::

	\vect{F} = \mat{R}_{L0}\left( \vect{k}\left(\mat{R}_{L0}^t\vect{AB}\right) + \vect{c}\left(\mat{R}_{L0}^t\vect{\dot {AB}}\right)\right)

La jacobienne de l'effort par rapport au vecteur d'état est de la forme : 

.. math::

	\mat{F}_q = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\frac{\partial\vect{F}}{\partial\vect{q}_1} = 
	-\mat{R}_{L0}\left(\mat{k}'\mat{R}_{L0}^t\left[ \begin{array}{c|c}
		\mat{I}_3
		&
		\mat{\chi}_1\left( \vect{p}_1, \vect{G_1A}|_1 \right)
	\end{array}\right]
	+
	\mat{c}'\mat{R}_{L0}^t\left[ \begin{array}{c|c}
		\mat{0}_3
		&
		\mat{\chi}_1\left( \vect{\dot p}_1, \vect{G_1A}|_1 \right)
	\end{array}\right]\right)
	

La jacobienne de l'effort par rapport à la dérivé du vecteur d'état est de la forme : 

.. math::

	\mat{F}_{\dot q} = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{\dot q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\frac{\partial\vect{F}}{\partial\vect{\dot q}_1} = 
	-\mat{R}_{L0}\mat{c}'\mat{R}_{L0}^t\left[ \begin{array}{c|c}
		\mat{I}_3
		&
		\mat{\chi}_1\left( \vect{p}_1, \vect{G_1A}|_1 \right)
	\end{array}\right]
   
.. _BushingNL_F_2s_TH:

Bushing non-linéaire en force entre 2 solides
---------------------------------------------

L'API découlant de l'intération est donnée :ref:`ici <BushingNL_F_2s>`.
On pose :

.. math::

	\mat{I}^* = \left[\begin{array}{cc} 1 & \vect{0} \\ \vect{0} & -\mat{I}_3 \end{array}\right]

On pose :

.. math::

	\left\{\begin{array}{ll}
		\vect{\Omega}_{1/0}       =& 2\vect{\psi}_{+}\!\left(\vect{p}_1\right) \vect{\dot p}_1 \\[2ex]
		\vect{\vect{G_1B}}        =& \vect{x}_2 - \vect{x}_1 + (2p_{20}^2 - 1) \vect{G_2B}|_2 + \mat{\chi}_0\left(\vect{p}_2, \vect{G_2B}|_2\right)\vect{p}_2 \\[2ex]
		\vect{\vect{\dot {G_1B}}} =& \vect{\dot x}_2 - \vect{\dot x}_1 + \mat{\chi}_1\left(\vect{p}_2, \vect{G_2B}|_2\right)\vect{\dot p}_2 \\[2ex]
	\end{array}\right.

On défini l'élongation et sa variation par l'expression suivante : 

.. math::

	\left\{\begin{array}{ll}
	\vect{AB}|_{L1} =&
	\mat{R}_{L1}^t
	\left(
		\frac{1}{2}\mat{\chi}_1\left(\vect{p}_1^*, \vect{G_1B} \right)\vect{p}_1^* - \vect{G_1B} - \vect{G_1A}|_1
	\right)\\[2ex]
	\vect{\dot {AB}}|_{L1} =& \mat{R}_{L1}^t\left(
			\frac{1}{2}\mat{\chi}_1\left(\vect{p}_1^*, \vect{\dot {G_1B}} \right)\vect{p}_1^* - \vect{\dot {G_1B}}
		  + \mat{\chi}_1\left(\vect{p}_1^*, \vect{G_1B} \right)\vect{\dot p}_1^*
			\right)
	\end{array}\right.

Expression de l'effort en fonction du vecteur d'état :

.. math::

	\vect{F} = \mat{R}_{1}\mat{R}_{L1}\left(\vect{k}\left(\vect{AB}|_1\right) + \vect{c} \left(\vect{\dot {AB}}|_1\right) \right)

La jacobienne de l'effort par rapport au vecteur d'état est de la forme : 

.. math::

	\mat{F}_q = \left[\begin{array}{c|c|c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{q}_1}  & \hdots & \frac{\partial\vect{F}}{\partial\vect{q}_2}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\left\{\begin{array}{ll}
	\frac{\partial\vect{F}}{\partial\vect{q}_1} = & 
	\mat{R}_{1}\mat{R}_{L1}\left(
	\mat{k}'\mat{R}_{L1}^t
		\left[\begin{array}{c|c}
			-\mat{\rho}_0^t\left( \vect{p}_1 \right) & \mat{\chi}_1\left(\vect{p}_1^*, \vect{G_1B}\right)\mat{I}^*
		\end{array}\right] 
	+
	\mat{c}'\mat{R}_{L1}^t
		\left[\begin{array}{l|l}
			- \mat{\rho}_1^t\left( \vect{q}_1, \vect{\dot q}_1 \right) &
			\left(
				  \mat{\chi}_1\left(\vect{\dot p}_1^*, \vect{G_1B} \right)
				+ \mat{\chi}_1\left(\vect{p}_1^*, \vect{\dot {G_1B}} \right)
			\right)\mat{I}^*
		\end{array}\right]
	\right)\\[2ex]
	& + \left[\begin{array}{l|l}
			\mat{0} &
			2\mat{\psi}_{+}\left( \vect{p}_1 \right)\overset{-}{\left(\mat{R}_{L1}\left(\vect{k}\left(\vect{AB}|_1\right) + \vect{c} \left(\vect{\dot {AB}}|_1\right) \right)\right)}
		\end{array}\right]\\[2ex]
	\frac{\partial\vect{F}}{\partial\vect{q}_2} = &
	\mat{R}_{1}\mat{R}_{L1}\left(
	\mat{k}'\mat{R}_{L1}^t\mat{\rho}_0^t\left( \vect{p}_1 \right)
		\left[\begin{array}{c|c}
				\mat{I}_3 & \mat{\chi}_1\left(\vect{p}_2, \vect{G_2B}|_2\right)
			\end{array}\right]
	+
	\mat{c}'\mat{R}_{L1}^t
		\left[\begin{array}{l|l}
			\mat{\rho}_1^t\left( \vect{q}_1, \vect{\dot q}_1 \right) &
			\mat{\rho}_0^t\left( \vect{q}_1 \right)\mat{\chi}_1\left(\vect{\dot p}_2, \vect{G_2B}|_2\right)
		  + \mat{\rho}_1^t\left( \vect{q}_1, \vect{\dot q}_1 \right)\mat{\chi}_1\left(\vect{p}_2, \vect{G_2B}|_2\right)
		\end{array}\right]
	\right)
	\end{array}\right.


La jacobienne de l'effort par rapport à la dérivé du vecteur d'état est de la forme : 

.. math::

	\mat{F}_{\dot q} = \left[\begin{array}{c|c|c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{\dot q}_1}  & \hdots & \frac{\partial\vect{F}}{\partial\vect{\dot q}_2}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\left\{\begin{array}{ll}
	\frac{\partial\vect{F}}{\partial\vect{\dot q}_1} = &
	\mat{R}_{1}\mat{R}_{L1}
	\mat{c}'\mat{R}_{L1}^t
		\left[\begin{array}{c|c}
			-\mat{\rho}_0^t\left( \vect{p}_1 \right) & \mat{\chi}_1\left(\vect{p}_1^*, \vect{G_1B}\right)\mat{I}^*
		\end{array}\right] \\[2ex]
	\frac{\partial\vect{F}}{\partial\vect{\dot q}_2} = &
	\mat{R}_{1}\mat{R}_{L1}
	\mat{k}'\mat{R}_{L1}^t\mat{\rho}_0^t\left( \vect{p}_1 \right)
		\left[\begin{array}{c|c}
				\mat{I}_3 & \mat{\chi}_1\left(\vect{p}_2, \vect{G_2B}|_2\right)
			\end{array}\right]
	\end{array}\right.
   
.. _BushingNL_M_1sFix_TH:

Bushing non-linéaire en moment entre 1 solide et le galiléen
------------------------------------------------------------

L'API découlant de l'intération est donnée :ref:`ici <BushingNL_M_1sFix>`.

On défini l'angle de rotation et sa variation par les expressions suivantes : 

.. math::

	\left\{\begin{array}{ll}
	\vect{\theta} =& 2\vect{\psi}_{-}\!\left(\vect{p}_0\right) \vect{p}_1. \vect{p}_{L1} \\[2ex]
	\vect{\dot {\theta}} =& 2\vect{\psi}_{+}\!\left(\vect{p}_1\right) \vect{\dot p}_1
	\end{array}\right.

Expression de l'effort en fonction du vecteur d'état :

.. math::

	\vect{F} = - \mat{R}_{L0}\left(\vect{k}\left(\vect{\theta}\right) + \vect{c}\left(\mat{R}_{L0}^t\vect{\dot {\theta}}\right)\right)

La jacobienne de l'effort par rapport au vecteur d'état est de la forme : 

.. math::

	\mat{F}_q = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\frac{\partial\vect{F}}{\partial\vect{q}_1} = 
	-\mat{R}_{L0}\left[ \begin{array}{c|c}
		\mat{0}_3
		&
		2\mat{k}'\vect{\psi}_{-}\!\left(\vect{q}_{L0}\right) \overset{-}{p}_{L1} - 2\mat{c}'\mat{R}_{L0}^t\vect{\psi}_{-}\!\left(\vect{\dot p}_1\right)
	\end{array}\right]
	

La jacobienne de l'effort par rapport à la dérivé du vecteur d'état est de la forme : 

.. math::

	\mat{F}_{\dot q} = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{\dot q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\mat{R}_{L0}\frac{\partial\vect{F}}{\partial\vect{\dot q}_1} = 
	\left[ \begin{array}{c|c}
		\mat{0}_3
		&
		2\mat{c}'\mat{R}_{L0}\vect{\psi}_{+}\!\left(\vect{p}_1\right)
	\end{array}\right]
   
.. _BushingNL_M_2s_TH:

Bushing non-linéaire en moment entre 2 solides
----------------------------------------------

L'API découlant de l'intération est donnée :ref:`ici <BushingNL_M_2s>`.

On défini l'angle de rotation et sa variation par les expressions suivantes : 

.. math::

	\left\{\begin{array}{ll}
	\vect{\theta} =& 2\vect{\psi}_{-}\!\left(\vect{p}_1.\vect{p}_{L1}\right) \vect{p}_2. \vect{p}_{L2} \\[2ex]
	\vect{\dot {\theta}} =& 2\vect{\psi}_{+}\!\left(\vect{p}_2\right) \vect{\dot p}_2 - 2\vect{\psi}_{+}\!\left(\vect{p}_1\right) \vect{\dot p}_1
	\end{array}\right.

Expression de l'effort en fonction du vecteur d'état :

.. math::

	\vect{F} = \mat{R}_{1}\mat{R}_{L1}\left(\mat{k}\left(\vect{\theta}\right) + \mat{c}\left(\mat{R}_{L1}^t\vect{\dot {\theta}}\right)\right)

La jacobienne de l'effort par rapport au vecteur d'état est de la forme : 

.. math::

	\mat{F}_q = \left[\begin{array}{c|c|c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{q}_1}  & \hdots & \frac{\partial\vect{F}}{\partial\vect{q}_2}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\left\{\begin{array}{ll}
	\frac{\partial\vect{F}}{\partial\vect{q}_1} = &
	\mat{R}_{1}\mat{R}_{L1}\left[ \begin{array}{c|c}
		\mat{0}_3
		&
		- 2\mat{k}'\vect{\psi}_{-}\!\left(\vect{q}_2.\vect{q}_{L2}\right) \overset{-}{p}_{L1} +
		2\mat{c}'\left(\mat{R}_{L1}^t\vect{\psi}_{+}\!\left(\vect{\dot p}_1\right) + 2\mat{\psi}_{-}\left(\vect{p}_1.\vect{p}_{L1}\right) \overset{+}{\dot \theta} \overset{-}{\vect{p}_{L1}} \right)
	\end{array}\right]\\[2ex]
		&
	\quad + \left[ \begin{array}{c|c}
		\mat{0}_3
		&
		2\mat{\psi}_{+}\left(\vect{p}_1.\vect{p}_{L1}\right)\overset{-}{\left(\mat{R}_{1}\left(\mat{k}\left(\vect{\theta}\right) + \mat{c}\left(\mat{R}_{L1}^t\vect{\dot {\theta}}\right)\right)\right)}\overset{-}{\vect{p}_{L1}}
	\end{array}\right]\\[2ex]
	\frac{\partial\vect{F}}{\partial\vect{q}_2} = &
	\mat{R}_{1}\mat{R}_{L1}\left[ \begin{array}{c|c}
		\mat{0}_3
		&
		\;\;\; 2\mat{k}'\vect{\psi}_{-}\!\left(\vect{q}_1.\vect{q}_{L1}\right) \overset{-}{p}_{L2} - 2\mat{c}'\mat{R}_{L1}^t\vect{\psi}_{+}\!\left(\vect{\dot p}_2\right)
	\end{array}\right]
	\end{array}\right.
	

La jacobienne de l'effort par rapport à la dérivé du vecteur d'état est de la forme : 

.. math::

	\mat{F}_{\dot q} = \left[\begin{array}{c|c|c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{\dot q}_1}  & \hdots & \frac{\partial\vect{F}}{\partial\vect{\dot q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\left\{\begin{array}{ll}
	\frac{\partial\vect{F}}{\partial\vect{\dot q}_1} = &
	\mat{R}_{1}\mat{R}_{L1}\left[ \begin{array}{c|c}
		\mat{0}_3
		&
		-2\mat{c}'\mat{R}_{L1}^t\vect{\psi}_{+}\!\left(\vect{p}_1\right)
	\end{array}\right]\\[2ex]
	\frac{\partial\vect{F}}{\partial\vect{\dot q}_2} = &
	\mat{R}_{1}\mat{R}_{L1}\left[ \begin{array}{c|c}
		\mat{0}_3
		&
		\;\;\; 2\mat{c}'\mat{R}_{L1}^t\vect{\psi}_{+}\!\left(\vect{p}_2\right)
	\end{array}\right]
	\end{array}\right.