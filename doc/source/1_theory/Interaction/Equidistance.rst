Equidistance
============

La liaison linéaire equidistance fait intervenir 2 corps et est défini par une tige rigide en liaison spherical avec les 2 corps.

+-----------------------------+
|Degrés de liberté            |
+===+==============+==========+
|   | Translations | Rotation |
+---+--------------+----------+
| X |            1 |        1 |
+---+--------------+----------+
| Y |            1 |        1 |
+---+--------------+----------+
| Y |            1 |        1 |
+---+--------------+----------+

La relation est :

.. math::

		\left|\vect{AB}\right|^2 = L_0^2

:math:`L_0` une constante scalaire.

.. _Equidistance_1sFix_TH:

Equidistance entre 1 solide et le galiléen
------------------------------------------

L'API découlant de l'intération est donnée :ref:`ici <Equidistance_1sFix>`.

On pose :

.. math::

	\left\{\begin{array}{ll}
		\vect{AB} =& \vect{x}_2 + \mat{\chi}_0\left( \vect{p}_2, \vect{G_2B}|_2 \right)\vect{p}_2 + \left( 2p_{20} - 1 \right)\vect{G_2B}|_2
			- \vect{x}_0 \\[2ex]
		\vect{\dot {AB}} =& \vect{\dot x}_2 + \mat{\chi}_1\left( \vect{p}_2, \vect{G_2B}|_2 \right)\vect{\dot p}_2 \\[2ex]
		\frac{\partial\vect{AB}}{\partial\vect{q}_1} =& \left[\begin{array}{l|l}
		\mat{I} & \mat{\chi}_1\left(\vect{p}_1, \vect{G_1B}|_1\right)
	\end{array}\right]
	\end{array}\right.

Expression de la contrainte et de ses 2 premières dérivés en fonction du vecteur d'état :

.. math::

	\left\{\begin{array}{rrr}
		\vect{g}(\vect{q}) =& \vect{AB}^t\vect{AB} - L_0^2\\[2ex]
		\vect{\dot g}(\vect{q}, \vect{\dot q}) =& 2\vect{AB}^t\vect{\dot{AB}}\\[2ex]
		\vect{\ddot g}(\vect{q}, \vect{\dot q}, \vect{\ddot q}) =& \mat{g}_q\vect{q} + \vect{L} \\[2ex]
		\vect{L} =& 2\left(\vect{\dot {AB}}^t\vect{\dot{AB}} + \vect{AB}^t\mat{\chi}_2\left( \vect{\dot p}_2, \vect{G_2B}|_2 \right)\vect{\dot p}_2\right)
	\end{array}\right.

Jacobienne de la contrainte par rapport au vecteur d'état est de la forme : 

.. math::
   :label: 3DEquidistance_1S_Jac

	\mat{g}_q = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{g}}{\partial\vect{q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::
   :label: 3DEquidistance_1S_Jac_Val

	\frac{\partial\vect{g}}{\partial\vect{q}_1} =& 
	2\vect{AB}^t\frac{\partial\vect{AB}}{\partial\vect{q}_1}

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
	2\left(
	\left[\begin{array}{c|c}
	\mat{0}_{3\text{x}3} & \mat{0}_{3\text{x}4} \\[2ex]\hline
	\mat{0}_{3\text{x}3} & \mat{\chi}_q\left(\vect{AB}, \vect{G_1B}|_1\right)
	\end{array}\right] + 
	\left(\frac{\partial\vect{AB}}{\partial\vect{q}_1}\right)^t
	\frac{\partial\vect{AB}}{\partial\vect{q}_1}
	\right)

La jacobienne de :math:`\mat{g}_q\vect{\ddot q}` est donné par :

.. math::

	\frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}} = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}_1}  & \hdots \\
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}_1} =& 2\left(
	\left[\begin{array}{l|l}
	\mat{0}_{1\text{x}3} & \vect{AB}^t\mat{\chi}_1\left( \vect{\ddot p}_1, \vect{G_1B}|_1 \right)
	\end{array}\right] +
	\left(\frac{\partial\vect{AB}}{\partial\vect{q}_1}\vect{\ddot q}_1\right)^t
	\frac{\partial\vect{AB}}{\partial\vect{q}_1}
	\right)
	

Les contributions aux équations de contrainte sont :math:`\vect{g}` , :math:`\vect{\dot g}` et :math:`\vect{L}` . Les termes :math:`\frac{\partial\vect{g}}{\partial\vect{q}}` , :math:`\frac{\partial\vect{\dot g}}{\partial\vect{\dot q}}` et :math:`\frac{\partial\vect{L}}{\partial\vect{\dot q}}`  sont définis en s'appuyant sur :numref:`Tab. %s  <DerivTabConstrains>` , :math:numref:`Eq. %s  <3DEquidistance_1S_Jac>` et :math:numref:`Eq. %s  <3DEquidistance_1S_Jac_Val>`. Les termes restants sont défini ci-après :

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
	2\left(
	\vect{\dot {AB}}^t\frac{\partial\vect{AB}}{\partial\vect{q}_1} + \left[\begin{array}{l|l}
	\mat{0}_{1\text{x}3} & \vect{AB}^t\mat{\chi}_1\left( \vect{\dot p}_1, \vect{G_1B}|_1 \right)
	\end{array}\right]
	\right)

.. _Equidistance_2s_TH:
   
Equidistance entre 2 solides
----------------------------

L'API découlant de l'intération est donnée :ref:`ici <Equidistance_2s>`.

On pose :

.. math::

	\left\{\begin{array}{ll}
		\vect{AB} =& \vect{x}_2 + \mat{\chi}_0\left( \vect{p}_2, \vect{G_2B}|_2 \right)\vect{p}_2 + \left( 2p_{20} - 1 \right)\vect{G_2B}|_2
			- \left( \vect{x}_1 + \mat{\chi}_0\left( \vect{p}_1, \vect{G_1A}|_1 \right)\vect{p}_1 + \left( 2p_{10} - 1 \right)\vect{G_1A}|_1 \right) \\[2ex]
		\vect{\dot {AB}} =& \vect{\dot x}_2 + \mat{\chi}_1\left( \vect{p}_2, \vect{G_2B}|_2 \right)\vect{\dot p}_2 \qquad\qquad\qquad\qquad
		           - \left( \vect{\dot x}_1 + \mat{\chi}_1\left( \vect{p}_1, \vect{G_1A}|_1 \right)\vect{\dot p}_1 \right) \\[2ex]
		\frac{\partial\vect{AB}}{\partial\vect{q}_1} =& - \left[\begin{array}{l|l}
		\mat{I} & \mat{\chi}_1\left(\vect{p}_1, \vect{G_1A}|_1\right)
	\end{array}\right] \\[2ex]
		\frac{\partial\vect{AB}}{\partial\vect{q}_2} =& \quad \left[\begin{array}{l|l}
		\mat{I} & \mat{\chi}_1\left(\vect{p}_2, \vect{G_2B}|_2\right)
	\end{array}\right]
	\end{array}\right.

Expression de la contrainte et de ses 2 premières dérivés en fonction du vecteur d'état :

.. math::

	\left\{\begin{array}{rrr}
		\vect{g}(\vect{q}) =& \vect{AB}^t\vect{AB}\\[2ex]
		\vect{\dot g}(\vect{q}, \vect{\dot q}) =& 2\vect{AB}^t\vect{\dot{AB}}\\[2ex]
		\vect{\ddot g}(\vect{q}, \vect{\dot q}, \vect{\ddot q}) =& \mat{g}_q\vect{q} + \vect{L} \\[2ex]
		\vect{L} =& 2\left(\vect{\dot {AB}}^t\vect{\dot{AB}} + \vect{AB}^t\left( \mat{\chi}_2\left( \vect{\dot p}_2, \vect{G_2B}|_2 \right)\vect{\dot p}_2 - \mat{\chi}_2\left( \vect{\dot p}_1, \vect{G_1A}|_1 \right)\vect{\dot p}_1 \right)\right)
	\end{array}\right.

Jacobienne de la contrainte par rapport au vecteur d'état est de la forme : 

.. math::
   :label: 3DEquidistance_2S_Jac

	\mat{g}_q = \left[\begin{array}{c|c|c|c|c}
		\hdots & \frac{\partial\vect{g}}{\partial\vect{q}_1}  & \hdots & \frac{\partial\vect{g}}{\partial\vect{q}_2} & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::
   :label: 3DEquidistance_2S_Jac_Val

	\left\{\begin{array}{lr}
		\frac{\partial\vect{g}}{\partial\vect{q}_1} =& 
		2\vect{AB}^t\frac{\partial\vect{AB}}{\partial\vect{q}_1}\\[2ex]
		\frac{\partial\vect{g}}{\partial\vect{q}_2} =& 
		2\vect{AB}^t\frac{\partial\vect{AB}}{\partial\vect{q}_2}
	\end{array}\right.

La contribution à la dynamique est :math:`\mat{g}_q^t\vect{\lambda}`, sa jacobienne est donné par :

.. math::

	\frac{\partial\mat{g}_q^t\vect{\lambda}}{\partial\vect{q}} = \left[\begin{array}{c|c|c|c|c}
		& \vdots &  & \vdots & \\\hline
		\hdots & \frac{\partial}{\partial\vect{q}_1}\left(\frac{\partial\vect{g}}{\partial\vect{q}_1}^t\vect{\lambda}\right) & \hdots & \frac{\partial}{\partial\vect{q}_1}\left(\frac{\partial\vect{g}}{\partial\vect{q}_2}^t\vect{\lambda}\right) \\\hline
		& \vdots &  & \vdots & \\\hline
		\hdots & \frac{\partial}{\partial\vect{q}_2}\left(\frac{\partial\vect{g}}{\partial\vect{q}_1}^t\vect{\lambda}\right) & \hdots &  \frac{\partial}{\partial\vect{q}_2}\left(\frac{\partial\vect{g}}{\partial\vect{q}_2}^t\vect{\lambda}\right) & \hdots \\\hline
		& \vdots &  & \vdots & 
	\end{array}\right]

et s'exprime par :

.. math::
 
	\left\{\begin{array}{ll}
		\frac{\partial\vect{g}_{\vect{q}_1}^t\vect{\lambda}}{\partial\vect{q}_1} = &
			2\lambda\left(
				\left[\begin{array}{c|c}
				\mat{0}_{3\text{x}3} & \mat{0}_{3\text{x}4} \\[2ex]\hline
				\mat{0}_{3\text{x}3} & \mat{\chi}_q\left(\vect{AB}, \vect{G_1B}|_1\right)
				\end{array}\right] + 
				\left(\frac{\partial\vect{AB}}{\partial\vect{q}_1}\right)^t
				\left( \mat{I}_3 - \frac{\vect{AB}\vect{AB}^t}{\vect{g}^2(\vect{q})} \right)
				\frac{\partial\vect{AB}}{\partial\vect{q}_1}
			\right) \\[4ex]
		\frac{\partial\vect{g}_{\vect{q}_1}^t\vect{\lambda}}{\partial\vect{q}_2} = \left(\frac{\partial\vect{g}_{\vect{q}_2}^t\vect{\lambda}}{\partial\vect{q}_1}\right)^t =&
			2\lambda
				\left(\frac{\partial\vect{AB}}{\partial\vect{q}_1}\right)^t
				\left( \mat{I}_3 - \frac{\vect{AB}\vect{AB}^t}{\vect{g}^2(\vect{q})} \right)
				\frac{\partial\vect{AB}}{\partial\vect{q}_2}
			\\[4ex]
		\frac{\partial\vect{g}_{\vect{q}_2}^t\vect{\lambda}}{\partial\vect{q}_2} = &
			2\lambda\left(
				\left[\begin{array}{c|c}
				\mat{0}_{3\text{x}3} & \mat{0}_{3\text{x}4} \\[2ex]\hline
				\mat{0}_{3\text{x}3} & \mat{\chi}_q\left(\vect{AB}, \vect{G_1B}|_1\right)
				\end{array}\right] + 
				\left(\frac{\partial\vect{AB}}{\partial\vect{q}_2}\right)^t
				\left( \mat{I}_3 - \frac{\vect{AB}\vect{AB}^t}{\vect{g}^2(\vect{q})} \right)
				\frac{\partial\vect{AB}}{\partial\vect{q}_2}
			\right)
	\end{array}\right.

La jacobienne de :math:`\mat{g}_q\vect{\ddot q}` est donné par :

.. math::

	\frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}} = \left[\begin{array}{c|c|c|c|c}
		\hdots & \frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}_1}  & \hdots & \frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}_2} & \hdots \\
	\end{array}\right]

Elle s'exprime par : 

.. math::

	\left\{\begin{array}{lr}
		\frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}_1} =& 
		2\left( \left(\frac{\partial\vect{AB}}{\partial\vect{q}_2}\vect{\ddot q}_2 + \frac{\partial\vect{AB}}{\partial\vect{q}_1}\vect{\ddot q}_1\right)^t\frac{\partial\vect{AB}}{\partial\vect{q}_1} -
		\left[\begin{array}{l|l}
		\mat{0}_{1\text{x}3} & \vect{AB}^t\mat{\chi}_1\left(\vect{\ddot q}_1, \vect{G_1A}|_1\right)
		\end{array}\right] 
		\right)\\[2ex]
		\frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}_2} =& 
		2\left( \left(\frac{\partial\vect{AB}}{\partial\vect{q}_2}\vect{\ddot q}_2 + \frac{\partial\vect{AB}}{\partial\vect{q}_1}\vect{\ddot q}_1\right)^t\frac{\partial\vect{AB}}{\partial\vect{q}_2} +
		\left[\begin{array}{l|l}
		\mat{0}_{1\text{x}3} & \vect{AB}^t\mat{\chi}_1\left(\vect{\ddot q}_2, \vect{G_2B}|_2\right)
		\end{array}\right] 
		\right)\\[2ex]
	\end{array}\right.

Les contributions aux équations de contrainte sont :math:`\vect{g}` , :math:`\vect{\dot g}` et :math:`\vect{L}` . Les termes :math:`\frac{\partial\vect{g}}{\partial\vect{q}}` , :math:`\frac{\partial\vect{\dot g}}{\partial\vect{\dot q}}` et :math:`\frac{\partial\vect{L}}{\partial\vect{\dot q}}`  sont définis en s'appuyant sur :numref:`Tab. %s  <DerivTabConstrains>` , :math:numref:`Eq. %s  <3DEquidistance_2S_Jac>` et :math:numref:`Eq. %s  <3DEquidistance_2S_Jac_Val>`. Les termes restants sont défini ci-après :

.. math::

	\left\{\begin{array}{ll}
		\frac{\partial\vect{L}}{\partial\vect{q}} =& \mat{0} \\[2ex]
		\frac{\partial\vect{\dot g}}{\partial\vect{q}} =& \left[\begin{array}{c|c|c|c|c}
		\hdots & \frac{\partial\vect{\dot g}}{\partial\vect{q}_1}  & \hdots & \frac{\partial\vect{\dot g}}{\partial\vect{q}_2} & \hdots \\
	\end{array}\right]
	\end{array}\right.

Où :math:`\frac{\partial\vect{\dot g}}{\partial\vect{q}}` s'exprime par :

.. math::

	\left\{\begin{array}{lr}
		\frac{\partial\vect{\dot g}}{\partial\vect{q}_1} =&
		2\left(\vect{\dot {AB}}\frac{\partial\vect{AB}}{\partial\vect{q}_1} -
		\vect{AB}\left[\begin{array}{l|l}
		\mat{0} & \mat{\chi}_1\left( \vect{\dot p}_1, \vect{G_1A}|_1 \right)
		\end{array}\right]
		\right)\\[2ex]
		\frac{\partial\vect{\dot g}}{\partial\vect{q}_2} =& 
		2\left(\vect{\dot {AB}}\frac{\partial\vect{AB}}{\partial\vect{q}_2} +
		\vect{AB}\left[\begin{array}{l|l}
		\mat{0} & \mat{\chi}_1\left( \vect{\dot p}_2, \vect{G_2B}|_2 \right)
		\end{array}\right]
		\right)
	\end{array}\right.