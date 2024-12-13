Bushing
=======

La liaison SpringDashpot fait intervenir 2 corps et est défini par l'action distante d'un ressort de raideur :math:`k` et d'un amortisseur d'amortissement :math:`c`.
   
.. _Bushing_F_1sFix_TH:

Bushing en force entre 1 solide et le galiléen
----------------------------------------------

L'API découlant de l'intération est donnée :ref:`ici <Bushing_F_1sFix>`.

On défini l'élongation et sa variation par l'expression suivante : 

.. math::

	\left\{\begin{array}{ll}
	\vect{AB} =& \vect{x}_0 - \vect{x}_1 - (2p_{10}^2 - 1)\vect{G_1A}|_1 - \mat{\chi}_0\left(\vect{p}_1, \vect{G_1A}|_1\right)\vect{p}_1 \\[2ex]
	\vect{\dot {AB}} =& - \vect{\dot x}_1 - \mat{\chi}_1\left(\vect{p}_1, \vect{G_1A}|_1\right)\vect{\dot p}_1
	\end{array}\right.

Expression de l'effort en fonction du vecteur d'état :

.. math::

	\vect{F} = k \vect{AB} + c \vect{\dot {AB}}

La jacobienne de l'effort par rapport au vecteur d'état est de la forme : 

.. math::

	\mat{F}_q = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\frac{\partial\vect{F}}{\partial\vect{q}_1} = 
	-k\left[ \begin{array}{c|c}
		\mat{I}_3
		&
		\mat{\chi}_1\left( \vect{p}_1, \vect{G_1A}|_1 \right)
	\end{array}\right]
	-
	c\left[ \begin{array}{c|c}
		\mat{0}_3
		&
		\mat{\chi}_1\left( \vect{\dot p}_1, \vect{G_1A}|_1 \right)
	\end{array}\right]
	

La jacobienne de l'effort par rapport à la dérivé du vecteur d'état est de la forme : 

.. math::

	\mat{F}_{\dot q} = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{\dot q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\frac{\partial\vect{F}}{\partial\vect{\dot q}_1} = 
	-c\left[ \begin{array}{c|c}
		\mat{I}_3
		&
		\mat{\chi}_1\left( \vect{p}_1, \vect{G_1A}|_1 \right)
	\end{array}\right]
   
.. _Bushing_F_2s_TH:

Bushing en force entre 2 solides
--------------------------------

L'API découlant de l'intération est donnée :ref:`ici <Bushing_F_2s>`.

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
	\vect{AB} =& \vect{\vect{G_1B}} - (2p_{10}^2 - 1) \vect{G_1A}|_1 - \mat{\chi}_0\left(\vect{p}_1, \vect{G_1A}|_1\right)\vect{p}_1\\[2ex]
	\vect{\dot {AB}} =& - \widetilde{\vect{\Omega}}_{1/0} \left(\vect{x}_2 - \vect{x}_1 + (2p_{20}^2 - 1) \vect{G_2B}|_2 + \mat{\chi}_0\left(\vect{p}_2, \vect{G_2B}|_2\right)\vect{p}_2 \right) + \vect{\vect{\dot {G_1B}}} \\[2ex]
	\end{array}\right.

Expression de l'effort en fonction du vecteur d'état :

.. math::

	\vect{F} = k \vect{AB} + c \vect{\dot {AB}}

La jacobienne de l'effort par rapport au vecteur d'état est de la forme : 

.. math::

	\mat{F}_q = \left[\begin{array}{c|c|c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{q}_1}  & \hdots & \frac{\partial\vect{F}}{\partial\vect{q}_2}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\left\{\begin{array}{ll}
	\frac{\partial\vect{F}}{\partial\vect{q}_1} = & 
	-k\left[ \begin{array}{c|c}
		\mat{I}_3
		&
		\mat{\chi}_1\left( \vect{p}_1, \vect{G_1A}|_1 \right)
	\end{array}\right]
	+c\left[ \begin{array}{c|c}
		\widetilde{\Omega}_{1/0}
		&
		-2\widetilde{G_1B}\vect{\psi}\!\left( \vect{\dot p}_1 \right)
	\end{array}\right]
	\\[2ex]
	\frac{\partial\vect{F}}{\partial\vect{q}_2} = &
	k\left[ \begin{array}{c|c}
		\mat{I}_3
		&
		\mat{\chi}_1\left( \vect{p}_2, \vect{G_2B}|_2 \right)
	\end{array}\right]
	+c\left[ \begin{array}{c|c}
		-\widetilde{\Omega}_{1/0}
		&
		-\widetilde{\Omega}_{1/0}\mat{\chi}_1\left( \vect{p}_2, \vect{G_2B}|_2 \right) + \mat{\chi}_1\left( \vect{\dot p}_2, \vect{G_2B}|_2 \right)
	\end{array}\right]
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
	-\left[ \begin{array}{c|c}
		\mat{I}_3
		&
		2\widetilde{G_1B}\vect{\psi}\!\left( \vect{p}_1 \right)
	\end{array}\right]\\[2ex]
	\frac{\partial\vect{F}}{\partial\vect{\dot q}_2} = &
	\left[ \begin{array}{c|c}
		\mat{I}_3
		&
		\mat{\chi}_1\left( \vect{p}_2, \vect{G_2B}|_2 \right)
	\end{array}\right]
	\end{array}\right.
   
.. _Bushing_M_1sFix_TH:

Bushing en moment entre 1 solide et le galiléen
-----------------------------------------------

L'API découlant de l'intération est donnée :ref:`ici <Bushing_M_1sFix>`.

On défini l'angle de rotation et sa variation par les expressions suivantes : 

.. math::

	\left\{\begin{array}{ll}
	\vect{\theta} =& 2\vect{\psi}_{+}\!\left(\vect{p}_0\right) \vect{p}_1. \vect{p}_{L1} \\[2ex]
	\vect{\dot {\theta}} =& 2\vect{\psi}_{+}\!\left(\vect{p}_1\right) \vect{\dot p}_1
	\end{array}\right.

Expression de l'effort en fonction du vecteur d'état :

.. math::

	\vect{F} = - k\vect{\theta} - c\vect{\dot {\theta}}

La jacobienne de l'effort par rapport au vecteur d'état est de la forme : 

.. math::

	\mat{F}_q = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\frac{\partial\vect{F}}{\partial\vect{q}_1} = 
	\left[ \begin{array}{c|c}
		\mat{0}_3
		&
		2k\vect{\psi}_{+}\!\left(\vect{q}_{L0}\right) \overset{+}{p}_{L1} - 2c\vect{\psi}_{+}\!\left(\vect{\dot p}_1\right)
	\end{array}\right]
	

La jacobienne de l'effort par rapport à la dérivé du vecteur d'état est de la forme : 

.. math::

	\mat{F}_{\dot q} = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{\dot q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\frac{\partial\vect{F}}{\partial\vect{\dot q}_1} = 
	\left[ \begin{array}{c|c}
		\mat{0}_3
		&
		2c\vect{\psi}_{+}\!\left(\vect{p}_1\right)
	\end{array}\right]
   
.. _Bushing_M_2s_TH:

Bushing en moment entre 2 solides
---------------------------------

L'API découlant de l'intération est donnée :ref:`ici <Bushing_M_2s>`.

On défini l'angle de rotation et sa variation par les expressions suivantes : 

.. math::

	\left\{\begin{array}{ll}
	\vect{\theta} =& 2\vect{\psi}_{+}\!\left(\vect{p}_1.\vect{p}_{L1}\right) \vect{p}_2. \vect{p}_{L2} \\[2ex]
	\vect{\dot {\theta}} =& 2\vect{\psi}_{+}\!\left(\vect{p}_2\right) \vect{\dot p}_2 - 2\vect{\psi}_{+}\!\left(\vect{p}_1\right) \vect{\dot p}_1
	\end{array}\right.

Expression de l'effort en fonction du vecteur d'état :

.. math::

	\vect{F} = k\vect{\theta} + c\vect{\dot {\theta}}

La jacobienne de l'effort par rapport au vecteur d'état est de la forme : 

.. math::

	\mat{F}_q = \left[\begin{array}{c|c|c|c|c}
		\hdots & \frac{\partial\vect{F}}{\partial\vect{q}_1}  & \hdots & \frac{\partial\vect{F}}{\partial\vect{q}_2}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\left\{\begin{array}{ll}
	\frac{\partial\vect{F}}{\partial\vect{q}_1} = &
	\left[ \begin{array}{c|c}
		\mat{0}_3
		&
		- 2k\vect{\psi}_{+}\!\left(\vect{q}_2.\vect{q}_{L2}\right) \overset{-}{p}_{L1} + 2c\vect{\psi}_{+}\!\left(\vect{\dot p}_1\right)
	\end{array}\right]\\[2ex]
	\frac{\partial\vect{F}}{\partial\vect{q}_2} = &
	\left[ \begin{array}{c|c}
		\mat{0}_3
		&
		\;\;\; 2k\vect{\psi}_{+}\!\left(\vect{q}_1.\vect{q}_{L1}\right) \overset{-}{p}_{L2} - 2c\vect{\psi}_{+}\!\left(\vect{\dot p}_2\right)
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
	\left[ \begin{array}{c|c}
		\mat{0}_3
		&
		-2c\vect{\psi}_{+}\!\left(\vect{p}_1\right)
	\end{array}\right]\\[2ex]
	\frac{\partial\vect{F}}{\partial\vect{\dot q}_2} = &
	\left[ \begin{array}{c|c}
		\mat{0}_3
		&
		\;\;\; 2c\vect{\psi}_{+}\!\left(\vect{p}_2\right)
	\end{array}\right]
	\end{array}\right.

