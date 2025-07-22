Slider
======

La liaison glissière fait intervenir 2 corps et est défini par le contact d'une tige à section rectangulaire dans un tube de même section.

+-----------------------------+
|Degrés de liberté            |
+===+==============+==========+
|   | Translations | Rotation |
+---+--------------+----------+
| X |            1 |        0 |
+---+--------------+----------+
| Y |            0 |        0 |
+---+--------------+----------+
| Y |            0 |        0 |
+---+--------------+----------+

Les relations sont :

.. math::

	\left\{\begin{array}{ll}
		\vect{AB}.\vect{e}_y & = 0 \\
		\vect{AB}.\vect{e}_z & = 0 \\
		\vect{p}_A - \vect{p}_B & = \vect{0} 
	\end{array}\right.

Le multiplicateur de Lagrange associé à la contrainte en translation est noté :math:`\lambda_t` et celui associé à la contrainte en rotation est noté :math:`\lambda_r` . Le multiplicateur de Lagrange de la contrainte de l'Embedding est : 

.. math::

   \lambda = \left[\begin{array}{c} \lambda_t \\ \lambda_r \end{array}\right]

On pose :

.. math::

	\mat{I}_{yz} = \left[\begin{array}{ccc} 
		0 & 1 & 0 \\
		0 & 0 & 1 \\
	\end{array}\right]

.. _Slider_1sFix_TH:

Slider entre 1 solide et le galiléen
------------------------------------

L'API découlant de l'intération est donnée :ref:`ici <Slider_1sFix>`.

Expression de la contrainte et de ses 2 premières dérivés en fonction du vecteur d'état :

.. math::

	\left\{\begin{array}{rl}
		\vect{g}(\vect{q}) =&
		\left[\begin{array}{l}
		    \mat{I}_{yz}\mat{R}_{L0}^t\left(\vect{x}_1 - \vect{x}_0 
			+ (2p_{10}^2 - 1) . \vect{G_1B}|_1 + \mat{\chi}_0\left(\vect{p}_1, \vect{G_1B}|_1\right)\vect{p}_1 \right)\\[2ex]
			\mat{\psi}_{+}\!\left(\vect{p}_{L1}\right)\vect{p}_1 - \vect{p}_{L0}
		\end{array}\right] \\[4ex]
		\vect{\dot g}(\vect{q}, \vect{\dot q}) =&
		\left[\begin{array}{l}
		    \mat{I}_{yz}\mat{R}_{L0}^t\left(\vect{\dot x}_1 \qquad\qquad\qquad\qquad\qquad\;\;
			+ \mat{\chi}_1\left(\vect{p}_1, \vect{G_1B}|_1\right)\vect{\dot p}_1\right) \\[2ex]
			\mat{\psi}_{+}\!\left(\vect{p}_{L1}\right)\vect{\dot p}_1
		\end{array}\right] \\[4ex]
		\vect{\ddot g}(\vect{q}, \vect{\dot q}, \vect{\ddot q}) =& \quad \mat{g}_q\vect{q} + \vect{L} \\[2ex]
		\vect{L} =& 
		\left[\begin{array}{ll}
		& \qquad \qquad \qquad \qquad \qquad \qquad \qquad
			\mat{R}_{L0}^t\mat{\chi}_2\left(\vect{\dot p}_1, \vect{G_1A}|_1\right)\vect{\dot p}_1 \\[2ex]
		\vect{0}_{3}
		\end{array}\right]
	\end{array}\right.

Jacobienne de la contrainte par rapport au vecteur d'état est de la forme : 

.. math::
   :label: 3DSlider_1S_Jac

	\mat{g}_q = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{g}}{\partial\vect{q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::
   :label: 3DSlider_1S_Jac_Val

	\frac{\partial\vect{g}}{\partial\vect{q}_1} =& 
	\left[\begin{array}{l|l}
		\mat{I} & \mat{I}_{yz}\mat{R}_{L0}^t\mat{\chi}_1\left(\vect{p}_1, \vect{G_1B}|_1\right) \\[1ex]\hline
		\mat{0}_{3\text{x}3} & \mat{\psi}_{+}\!\left(\vect{p}_{L1}\right)
	\end{array}\right]

La contribution à la dynamique est :math:`\mat{g}_q^t\vect{\lambda}`, sa jacobienne est donné par :

.. math::

	\frac{\partial\mat{g}_q^t\vect{\lambda}}{\partial\vect{q}} = \left[\begin{array}{c|c|c}
		 & \vdots &  \\\hline
		\hdots & \frac{\partial}{\partial\vect{q}_1}\left(\frac{\partial\vect{g}}{\partial\vect{q}_1}^t\vect{\lambda}\right) & \hdots \\\hline
		& \vdots & 
	\end{array}\right]

et s'exprime par :

.. math::
 
	\frac{\partial\vect{g}_{\vect{q}_1}^t\vect{\lambda}}{\partial\vect{q}_1} = &
	\left[\begin{array}{c|c}
		\mat{0}_{3\text{x}3} & \mat{0}_{3\text{x}4} \\[2ex]\hline
		\mat{0}_{4\text{x}3} &
		\mat{\chi}_q\left(\mat{R}_{L0}\mat{I}_{yz}^t\lambda_t, \vect{G_1B}|_1\right)
	\end{array}\right]

La jacobienne de :math:`\mat{g}_q\vect{\ddot q}` est donné par :

.. math::

	\frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}} = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}_1}  & \hdots \\
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}_1} =& 
	\left[\begin{array}{c|c}
		\mat{0}_{2\text{x}3} & \mat{I}_{yz}\mat{R}_{L0}^t\mat{\chi}_1\left(\vect{\ddot p}_1, \vect{G_1B}|_1\right) \\[2ex]\hline
		\mat{0}_{3\text{x}3} & \mat{0}_{3\text{x}4}
	\end{array}\right]

Les contributions aux équations de contrainte sont :math:`\vect{g}` , :math:`\vect{\dot g}` et :math:`\vect{L}` . Les termes :math:`\frac{\partial\vect{g}}{\partial\vect{q}}` , :math:`\frac{\partial\vect{\dot g}}{\partial\vect{\dot q}}` et :math:`\frac{\partial\vect{L}}{\partial\vect{\dot q}}`  sont définis en s'appuyant sur :numref:`Tab. %s  <DerivTabConstrains>` , :math:numref:`Eq. %s  <3DSlider_1S_Jac>` et :math:numref:`Eq. %s  <3DSlider_1S_Jac_Val>`. Les termes restants sont défini ci-après :

.. math::

	\left\{\begin{array}{ll}
		\frac{\partial\vect{L}}{\partial\vect{q}} =& \mat{0} \\[2ex]
		\frac{\partial\vect{\dot g}}{\partial\vect{q}} =& \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{\dot g}}{\partial\vect{q}_1}  & \hdots \\
	\end{array}\right]
	\end{array}\right.

Où :math:`\frac{\partial\vect{\dot g}}{\partial\vect{q}}` s'exprime par :

.. math::

	\frac{\partial\vect{\dot g}}{\partial\vect{q}_1} =& 
	\left[\begin{array}{c|c}
		\mat{0}_{2\text{x}3} & \mat{I}_{yz}\mat{R}_{L0}^t\mat{\chi}_1\left(\vect{\dot p}_1, \vect{G_1B}|_1\right) \\[1ex]\hline
		\mat{0}_{3\text{x}3} & \mat{0}_{3\text{x}4}
	\end{array}\right]

.. _Slider_2s_TH:
   
Slider entre 2 solides
----------------------

L'API découlant de l'intération est donnée :ref:`ici <Slider_2s>`.

On pose :

.. math::

	\mat{I}^* = \left[\begin{array}{cc} 1 & \vect{0} \\ \vect{0} & -\mat{I}_3 \end{array}\right]


Pour simplifier les expressions on pose :

.. math::

	\left\{\begin{array}{ll}
		\vect{G_1B} =& \vect{x}_2 - \vect{x}_1 + (2p_{20}^2 - 1) . \vect{G_2B}|_2 + \mat{\chi}_0\left(\vect{p}_2, \vect{G_2B}|_1\right)\vect{p}_2 \\[2ex]
		\vect{\dot {G_1B}} =& \vect{\dot x}_2 - \vect{\dot x}_1 + \mat{\chi}_1\left(\vect{p}_2, \vect{G_2B}|_2\right)\vect{\dot p}_2
	\end{array}\right.

Expression de la contrainte et de ses 2 premières dérivés en fonction du vecteur d'état :

.. math::

	\left\{\begin{array}{rl}
		\vect{g}(\vect{q}) =& 
		\left[ \begin{array}{l}
		    \mat{I}_{yz}\mat{R}_{L1}^t\left(
				\frac{1}{2}\mat{\chi}_1\left(\vect{p}_1^*, \vect{G_1B} \right)\vect{p}_1^* - \vect{G_1B} - \vect{G_1A}|_1
			\right)\qquad \qquad\, \\[2ex]
			\mat{\psi}_{+}\!\left(\vect{G_2B}|_2\right)\vect{p}_2 - \mat{\psi}_{+}\!\left(\vect{G_1A}|_1\right)\vect{p}_1
		\end{array} \right] \\[4ex]
		\vect{\dot g}(\vect{q}, \vect{\dot q}) = &
		\left[\begin{array}{l}
			\mat{I}_{yz}\mat{R}_{L1}^t\left(
			\frac{1}{2}\mat{\chi}_1\left(\vect{p}_1^*, \vect{\dot {G_1B}} \right)\vect{p}_1^* - \vect{\dot {G_1B}}
		  + \mat{\chi}_1\left(\vect{p}_1^*, \vect{G_1B} \right)\vect{\dot p}_1^*
			\right)\\[2ex]
			\mat{\psi}_{+}\!\left(\vect{G_2B}|_2\right)\vect{\dot p}_2 - \mat{\psi}_{+}\!\left(\vect{G_1A}|_1\right)\vect{\dot p}_1
		\end{array}\right] \\[4ex]
		\vect{\ddot g}(\vect{q}, \vect{\dot q}, \vect{\ddot q}) =& \mat{g}_q\vect{q} + \vect{L} \\[2ex]
		\vect{L} =& 
		\left[\begin{array}{l}
		    \mat{I}_{yz}\mat{R}_{L1}^t\left(
				\mat{\chi}_1\left(\vect{\dot p}_1^*, \vect{G_1B} \right)\vect{\dot p}_1^*
			  + \mat{\chi}_1\left(\vect{p}_1^*, \vect{\dot {G_1B}} \right)\vect{\dot p}_1^*
			  + \mat{\chi}_1\left(\vect{p}_1^*, \mat{\chi}_1\left(\vect{\dot p}_2, \vect{G_2B} \right)\vect{\dot p}_2 \right)\vect{p}_1^*
			  - \mat{\chi}_1\left(\vect{\dot p}_2, \vect{G_2B} \right)\vect{\dot p}_2
			\right) \\[2ex]
			\vect{0}_{3}
		\end{array}\right]
	\end{array}\right.


Jacobienne de la contrainte par rapport au vecteur d'état est de la forme : 

.. math::
   :label: 3DSlider_2S_Jac

	\mat{g}_q = \left[\begin{array}{c|c|c|c|c}
		\hdots & \frac{\partial\vect{g}}{\partial\vect{q}_1}  & \hdots & \frac{\partial\vect{g}}{\partial\vect{q}_2} & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::
   :label: 3DSlider_2S_Jac_Val

	\left\{\begin{array}{lr}
		\frac{\partial\vect{g}}{\partial\vect{q}_1} =& 
		\left[\begin{array}{r}
			\mat{I}_{yz}\mat{R}_{L1}^t\left[\begin{array}{c|c}
				-\mat{\rho}_0^t\left( \vect{p}_1 \right) & \mat{\chi}_1\left(\vect{p}_1^*, \vect{G_1B}\right)\mat{I}^*
			\end{array}\right] \\[2ex]
			\left[\begin{array}{c|c}
				\quad\;\; \mat{0}_{3\text{x}3} \;\; & \quad\; \mat{\psi}_{+}\!\left(\vect{G_1A}|_1\right) \quad\;
			\end{array}\right]
		\end{array}\right] \\[4ex]
		\frac{\partial\vect{g}}{\partial\vect{q}_2} =& 
		\left[\begin{array}{r}\quad\,
			\mat{I}_{yz}\mat{R}_{L1}^t\mat{\rho}_0^t\left( \vect{p}_1 \right)\left[\begin{array}{c|c}
				\mat{I}_3 & \mat{\chi}_1\left(\vect{p}_2, \vect{G_2B}|_2\right)
			\end{array}\right] \\[2ex]
			\left[\begin{array}{c|c}
				\mat{0}_{3\text{x}3} & \;\;\> \mat{\psi}_{+}\!\left(\vect{G_2B}|_2\right) \;\;\;
			\end{array}\right]
		\end{array}\right]
	\end{array}\right.
	

La contribution à la dynamique est :math:`\mat{g}_q^t\vect{\lambda}`, sa jacobienne est donné par :

.. math::

	\frac{\partial\mat{g}_q^t\vect{\lambda}}{\partial\vect{q}} = \left[\begin{array}{c|c|c|c|c}
		 & \vdots &  & \vdots & \\\hline
		\hdots & \frac{\partial}{\partial\vect{q}_1}\left(\frac{\partial\vect{g}}{\partial\vect{q}_1}^t\vect{\lambda}\right) & \hdots & \frac{\partial}{\partial\vect{q}_1}\left(\frac{\partial\vect{g}}{\partial\vect{q}_2}^t\vect{\lambda}\right) \\\hline
		& \vdots &  & \vdots & \\\hline
		\hdots & \frac{\partial}{\partial\vect{q}_1}\left(\frac{\partial\vect{g}}{\partial\vect{q}_2}^t\vect{\lambda}\right) & \hdots &  \frac{\partial}{\partial\vect{q}_2}\left(\frac{\partial\vect{g}}{\partial\vect{q}_2}^t\vect{\lambda}\right) & \hdots \\\hline
		& \vdots &  & \vdots & 
	\end{array}\right]

et s'exprime par :

.. math::
 
	\left\{\begin{array}{ll}
		\frac{\partial\vect{g}_{\vect{q}_1}^t\vect{\lambda}}{\partial\vect{q}_1} = &
		\left[\begin{array}{c|c}
			\mat{0}_{3\text{x}3} & \mat{\chi}_1(\vect{p}_1, \mat{R}_{L1}\mat{I}_{yz}^t\lambda_t) \\[2ex]\hline
			\mat{\chi}_1^t(\vect{p}_1, \mat{R}_{L1}\mat{I}_{yz}^t\lambda_t) &
			\mat{I}^*\mat{\chi}_q\left(\mat{R}_{L1}\mat{I}_{yz}^t\lambda_t, \vect{G_1B}\right)\mat{I}^*
		\end{array}\right] \\[4ex]
		\frac{\partial\vect{g}_{\vect{q}_1}^t\vect{\lambda}}{\partial\vect{q}_2} = \left(\frac{\partial\vect{g}_{\vect{q}_2}^t\vect{\lambda}}{\partial\vect{q}_1}\right)^t =&
		\left[\begin{array}{c}
			\mat{0}_{3\text{x}7} \\[2ex]\hline
			\mat{\chi}_1^t\left(\vect{p}_1, \mat{R}_{L1}\mat{I}_{yz}^t\lambda_t\right) \left[\begin{array}{c|c} \mat{I}_3 & \mat{\chi}_1\left( \vect{q}_2, \vect{G_2B}|_2 \right) \end{array}\right]
		\end{array}\right] \\[4ex]
		\frac{\partial\vect{g}_{\vect{q}_2}^t\vect{\lambda_t}}{\partial\vect{q}_2} = &
		\left[\begin{array}{c|c}
			\mat{0}_{3\text{x}3} & \mat{0}_{3\text{x}4} \\[2ex]\hline
			\mat{0}_{4\text{x}3} &
			\mat{\chi}_q\left(\mat{\rho}_0\left( \vect{p}_1 \right)\mat{R}_{L1}\mat{I}_{yz}^t\lambda_t, \vect{G_2B}|_2\right)
		\end{array}\right]
	\end{array}\right.

La jacobienne de :math:`\mat{g}_q\vect{\ddot q}` est donné par :

.. math::

	\frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}} = \left[\begin{array}{c|c|c|c|c}
		\hdots & \frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}_1}  & \hdots & \frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}_2} & \hdots \\
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\left\{\begin{array}{ll}
		\frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}_1} =& 
		\mat{I}_{yz}\mat{R}_{L1}^t\left[\begin{array}{l|l}
			\mat{\rho}_3^t\left( \vect{q}_1, \vect{\ddot q}_1 \right) &
			\left(
				- \mat{\chi}_1\left(\vect{p}_1^*, \vect{\ddot x}_1 \right)
				+ \mat{\chi}_1\left( \vect{\ddot p}_1^*, \vect{G_1B} \right)
				+ \mat{\chi}_1\left( \vect{p}_1^*, \vect{\ddot x}_2 + \mat{\chi}_1\left( \vect{p}_2, \vect{G_2B}|_2 \right)\vect{\ddot p}_2 \right)
			\right)\mat{I}^*\\[2ex]\hline
			\mat{0}_{3\text{x}3} & \mat{0}_{3\text{x}4}
		\end{array}\right] \\[4ex]
		\frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}_2} =& 
		\mat{I}_{yz}\mat{R}_{L1}^t\left[\begin{array}{l|l}
			\mat{\rho}_3^t\left( \vect{q}_1, \vect{\ddot q}_1 \right) &
			\mat{\rho}_0\left( \vect{q}_1 \right)\mat{\chi}_1\left(\vect{\ddot p}_2, \vect{G_2B}|_2\right)
		  + \mat{\rho}_3^t\left( \vect{q}_1, \vect{\ddot q}_1 \right)\mat{\chi}_1\left(\vect{p}_2, \vect{G_2B}|_2\right) \\[2ex]\hline
			\mat{0}_{3\text{x}3} & \mat{0}_{3\text{x}4}
		\end{array}\right]
	\end{array}\right.

Les contributions aux équations de contrainte sont :math:`\vect{g}` , :math:`\vect{\dot g}` et :math:`\vect{L}` . Les termes :math:`\frac{\partial\vect{g}}{\partial\vect{q}}` , :math:`\frac{\partial\vect{\dot g}}{\partial\vect{\dot q}}` et :math:`\frac{\partial\vect{L}}{\partial\vect{\dot q}}`  sont définis en s'appuyant sur :numref:`Tab. %s  <DerivTabConstrains>` , :math:numref:`Eq. %s  <3DSlider_2S_Jac>` et :math:numref:`Eq. %s  <3DSlider_2S_Jac_Val>`. Les termes restants sont défini ci-après :

.. math::

	\left\{\begin{array}{ll}
		\frac{\partial\vect{L}}{\partial\vect{q}} =& \left[\begin{array}{c|c|c|c|c}
		\hdots & \frac{\partial\vect{L}}{\partial\vect{q}_1}  & \hdots & \frac{\partial\vect{L}}{\partial\vect{q}_2} & \hdots \\
	\end{array}\right] \\[2ex]
		\frac{\partial\vect{\dot g}}{\partial\vect{q}} =& \left[\begin{array}{c|c|c|c|c}
		\hdots & \frac{\partial\vect{\dot g}}{\partial\vect{q}_1}  & \hdots & \frac{\partial\vect{\dot g}}{\partial\vect{q}_2} & \hdots \\
	\end{array}\right]
	\end{array}\right.

Où :math:`\frac{\partial\vect{L}}{\partial\vect{q}}` s'exprime par :

.. math::

	\left\{\begin{array}{lr}
		\frac{\partial\vect{L}}{\partial\vect{q}_1} =& 
		\mat{I}_{yz}\mat{R}_{L1}^t\left[\begin{array}{l|l}
			- \mat{\rho}_2^t\left( \vect{\dot q}_1 \right) &
			\left(
				\mat{\chi}_1\left(\vect{\dot p}_1^*, \vect{\dot {G_1B}} \right)
				+ \mat{\chi}_1\left(\vect{p}_1^*, \mat{\chi}_1\left( \vect{\dot p}_2, \vect{G_2B}|_2 \right)\vect{\dot p}_2 \right)
			\right)\mat{I}^* \\[2ex]\hline
			\mat{0}_{3\text{x}3} & \mat{0}_{3\text{x}4}
		\end{array}\right] \\[4ex]
		\frac{\partial\vect{L}}{\partial\vect{q}_2} =& 
		\mat{I}_{yz}\mat{R}_{L1}^t\left[\begin{array}{l|l}
			\mat{\rho}_2^t\left( \vect{\dot q}_1 \right) &
			\mat{\rho}_1^t\left( \vect{q}_1, \vect{\dot q}_1 \right)\mat{\chi}_1\left(2\vect{\dot p}_2, \vect{G_2B}|_2\right)
		  + \mat{\rho}_2^t\left( \vect{\dot q}_1 \right)\mat{\chi}_1\left(\vect{p}_2, \vect{G_2B}|_2\right) \\[2ex]\hline
			\mat{0}_{3\text{x}3} & \mat{0}_{3\text{x}4}
		\end{array}\right]
	\end{array}\right.

Où :math:`\frac{\partial\vect{\dot g}}{\partial\vect{q}}` s'exprime par :

.. math::

	\left\{\begin{array}{lr}
		\frac{\partial\vect{\dot g}}{\partial\vect{q}_1} =& 
		\mat{I}_{yz}\mat{R}_{L1}\left[\begin{array}{l|l}
			- \mat{\rho}_1^t\left( \vect{q}_1, \vect{\dot q}_1 \right) &
			\left(
				- \mat{\chi}_1\left(\vect{\dot p}_1^*, \vect{G_1B} \right)
				+ \mat{\chi}_1\left(\vect{p}_1^*, \vect{\dot {G_1B}} \right)
			\right)\mat{I}^* \\[2ex]\hline
			\mat{0}_{3\text{x}3} & \mat{0}_{3\text{x}4}
		\end{array}\right] \\[4ex]
		\frac{\partial\vect{\dot g}}{\partial\vect{q}_2} =& 
		\mat{I}_{yz}\mat{R}_{L1}\left[\begin{array}{l|l}
			\mat{\rho}_1^t\left( \vect{q}_1, \vect{\dot q}_1 \right) &
			\mat{\rho}_0^t\left( \vect{q}_1 \right)\mat{\chi}_1\left(\vect{\dot p}_2, \vect{G_2B}|_2\right)
		  + \mat{\rho}_1^t\left( \vect{q}_1, \vect{\dot q}_1 \right)\mat{\chi}_1\left(\vect{p}_2, \vect{G_2B}|_2\right) \\[2ex]\hline
			\mat{0}_{3\text{x}3} & \mat{0}_{3\text{x}4}
		\end{array}\right]
	\end{array}\right.