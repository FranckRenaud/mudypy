Hinge
=====

La liaison pivot fait intervenir 2 corps et est défini par 2 contacts :
 
.. hlist::
	:columns: 1
	
	* Une tige à section circulaire dans un tube de même section.
	* Un appui plan orthogonal à l'axe de la tige.

+-----------------------------+
|Degrés de liberté            |
+===+==============+==========+
|   | Translations | Rotation |
+---+--------------+----------+
| X |            0 |        0 |
+---+--------------+----------+
| Y |            0 |        0 |
+---+--------------+----------+
| Y |            0 |        1 |
+---+--------------+----------+

Les relations sont :

.. math::

	\left\{\begin{array}{ll}
		\vect{AB}& = \vect{0} \\
		\left(\vect{p}_{L0}^* . \vect{p}_B\right).\vect{e_x} & = 0 \\
		\left(\vect{p}_A^* . \vect{p}_B\right).\vect{e_y} & = 0
	\end{array}\right.

Le multiplicateur de Lagrange associé à la contrainte en translation est noté :math:`\lambda_t` et celui associé à la contrainte en rotation est noté :math:`\lambda_r` . Le multiplicateur de Lagrange de la contrainte de l'Embedding est : 

.. math::

   \lambda = \left[\begin{array}{c} \lambda_t \\ \lambda_r \end{array}\right]

On pose :

.. math::

	\mat{I}_{xy} = \left[\begin{array}{ccc} 
		1 & 0 & 0 \\
		0 & 1 & 0 \\
	\end{array}\right]

.. _Hinge_1sFix_TH:

Hinge entre 1 solide et le galiléen
-----------------------------------

L'API découlant de l'intération est donnée :ref:`ici <Hinge_1sFix>`.

Expression de la contrainte et de ses 2 premières dérivés en fonction du vecteur d'état :

.. math::

	\left\{\begin{array}{rl}
		\vect{g}(\vect{q}) =&
		\left[\begin{array}{ll}
		    \vect{x}_1 - \vect{x}_0 & 
			+ (2p_{10}^2 - 1) . \vect{G_1B}|_1 + \mat{\chi}_0\left(\vect{p}_1, \vect{G_1B}|_1\right)\vect{p}_1 \\[2ex]
			\mat{I}_{xy}\left(\mat{\psi}_{+}\!\left(\vect{p}_{L1}\right)\vect{p}_1 - \vect{p}_{L0} \right)
		\end{array}\right] \\[4ex]
		\vect{\dot g}(\vect{q}, \vect{\dot q}) =&
		\left[\begin{array}{ll}
		    \vect{\dot x}_1 \qquad \qquad \qquad \qquad \qquad \qquad \quad \qquad \quad \;\;& 
			+\, \mat{\chi}_1\left(\vect{p}_1, \vect{G_1B}|_1\right)\vect{\dot p}_1 \\[2ex]
			\mat{I}_{xy}\left(\mat{\psi}_{+}\!\left(\vect{p}_{L1}\right)\vect{\dot p}_1\right)
		\end{array}\right] \\[4ex]
		\vect{\ddot g}(\vect{q}, \vect{\dot q}, \vect{\ddot q}) =& \quad \mat{g}_q\vect{q} + \vect{L} \\[2ex]
		\vect{L} =& 
		\left[\begin{array}{ll}
		& \qquad \qquad \qquad \qquad \qquad \qquad \qquad \qquad \qquad
			\mat{\chi}_2\left(\vect{\dot p}_1, \vect{G_1B}|_1\right)\vect{\dot p}_1 \\[2ex]
		\vect{0} 
		\end{array}\right]
	\end{array}\right.

Jacobienne de la contrainte par rapport au vecteur d'état est de la forme : 

.. math::
   :label: 3DHinge_1S_Jac

	\mat{g}_q = \left[\begin{array}{c|c|c}
		\hdots & \frac{\partial\vect{g}}{\partial\vect{q}_1}  & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::
   :label: 3DHinge_1S_Jac_Val

	\frac{\partial\vect{g}}{\partial\vect{q}_1} =& 
	\left[\begin{array}{l|l}
		\mat{I} & \mat{\chi}_1\left(\vect{p}_1, \vect{G_1B}|_1\right) \\[1ex]\hline
		\mat{0}_{2\text{x}3} & \mat{I}_{xy}\mat{\psi}_{+}\!\left(\vect{p}_{L1}\right)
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
		\mat{\chi}_q\left(\lambda_t, \vect{G_1B}|_1\right)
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
		\mat{0}_{3\text{x}3} & -\mat{\chi}_1\left(\vect{\ddot p}_1, \vect{G_1B}|_1\right) \\[2ex]\hline
		\mat{0}_{2\text{x}3} & \mat{0}_{2\text{x}4}
	\end{array}\right]

Les contributions aux équations de contrainte sont :math:`\vect{g}` , :math:`\vect{\dot g}` et :math:`\vect{L}` . Les termes :math:`\frac{\partial\vect{g}}{\partial\vect{q}}` , :math:`\frac{\partial\vect{\dot g}}{\partial\vect{\dot q}}` et :math:`\frac{\partial\vect{L}}{\partial\vect{\dot q}}`  sont définis en s'appuyant sur :numref:`Tab. %s  <DerivTabConstrains>` , :math:numref:`Eq. %s  <3DHinge_1S_Jac>` et :math:numref:`Eq. %s  <3DHinge_1S_Jac_Val>`. Les termes restants sont défini ci-après :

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
		\mat{0}_{3\text{x}3} & \mat{\chi}_1\left(\vect{\dot p}_1, \vect{G_1B}|_1\right) \\[1ex]\hline
		\mat{0}_{2\text{x}3} & \mat{0}_{2\text{x}4}
	\end{array}\right]

.. _Hinge_2s_TH:
   
Hinge entre 2 solides
---------------------

L'API découlant de l'intération est donnée :ref:`ici <Hinge_2s>`.

Expression de la contrainte et de ses 2 premières dérivés en fonction du vecteur d'état :

.. math::

	\left\{\begin{array}{rl}
		\vect{g}(\vect{q}) =& 
		\left[\begin{array}{lll}
		    \vect{x}_2 - \vect{x}_1 & 
			+ (2p_{20}^2 - 1) . \vect{G_2B}|_2 + \mat{\chi}_0\left(\vect{p}_2, \vect{G_2B}|_2\right)\vect{p}_2 &
			- (2p_{10}^2 - 1) . \vect{G_1A}|_1 - \mat{\chi}_0\left(\vect{p}_1, \vect{G_1A}|_1\right)\vect{p}_1 \\[2ex]
			\mat{I}_{xy}\left(\mat{\psi}_{+}\!\left(\vect{p}_{L2}\right)\vect{p}_2 - \mat{\psi}_{+}\!\left(\vect{p}_{L1}\right)\vect{p}_1\right)
		\end{array}\right] \\[4ex]
		\vect{\dot g}(\vect{q}, \vect{\dot q}) =&
		\left[\begin{array}{lll}
			\vect{\dot x}_2 - \vect{\dot x}_1 & 
			\qquad\qquad\qquad\quad \;\;\,
			+ \mat{\chi}_1\left(\vect{p}_2, \vect{G_2B}|_2\right)\vect{\dot p}_2 & 
			\qquad\qquad\qquad\quad \;\;\,
		    - \mat{\chi}_1\left(\vect{p}_1, \vect{G_1A}|_1\right)\vect{\dot p}_1 \\[2ex]
			\mat{I}_{xy}\left(\mat{\psi}_{+}\!\left(\vect{p}_{L2}\right)\vect{\dot p}_2 - \mat{\psi}_{+}\!\left(\vect{p}_{L1}\right)\vect{\dot p}_1\right)
		\end{array}\right] \\[4ex]
		\vect{\ddot g}(\vect{q}, \vect{\dot q}, \vect{\ddot q}) =& \mat{g}_q\vect{q} + \vect{L} \\[2ex]
		\vect{L} =& 
		\left[\begin{array}{lll}
			& \qquad\qquad\qquad\qquad\qquad\qquad\qquad\qquad\qquad\qquad\quad\qquad \;\;\;
			\mat{\chi}_2\left(\vect{\dot p}_2, \vect{G_2B}|_2\right)\vect{\dot p}_2 &
			\qquad\qquad\qquad\quad \;\;\,
		  - \mat{\chi}_2\left(\vect{\dot p}_1, \vect{G_1A}|_1\right)\vect{\dot p}_1 \\[2ex]
			\vect{0}
		\end{array}\right]
	\end{array}\right.


Jacobienne de la contrainte par rapport au vecteur d'état est de la forme : 

.. math::
   :label: 3DHinge_2S_Jac

	\mat{g}_q = \left[\begin{array}{c|c|c|c|c}
		\hdots & \frac{\partial\vect{g}}{\partial\vect{q}_1}  & \hdots & \frac{\partial\vect{g}}{\partial\vect{q}_2} & \hdots
	\end{array}\right]

Elle s'exprime par : 

.. math::
   :label: 3DHinge_2S_Jac_Val

	\left\{\begin{array}{lr}
		\frac{\partial\vect{g}}{\partial\vect{q}_1} =& 
	  - \left[\begin{array}{c|c}
			\mat{I} & \mat{\chi}_1\left(\vect{p}_1, \vect{G_1A}|_1\right) \\[1ex]\hline
			\mat{0}_{2\text{x}3} & \mat{I}_{xy}\mat{\psi}_{+}\!\left(\vect{p}_{L1}\right)
		\end{array}\right] \\[4ex]
		\frac{\partial\vect{g}}{\partial\vect{q}_2} =& 
		\left[\begin{array}{c|c}
			\mat{I} & \mat{\chi}_1\left(\vect{p}_2, \vect{G_2B}|_2\right) \\[1ex]\hline
			\mat{0}_{2\text{x}3} & \mat{I}_{xy}\mat{\psi}_{+}\!\left(\vect{p}_{L2}\right)
		\end{array}\right]
	\end{array}\right.

La contribution à la dynamique est :math:`\mat{g}_q^t\vect{\lambda}`, sa jacobienne est donné par :

.. math::

	\frac{\partial\mat{g}_q^t\vect{\lambda}}{\partial\vect{q}} = \left[\begin{array}{c|c|c|c|c}
		 & \vdots &  & \vdots & \\\hline
		\hdots & \frac{\partial}{\partial\vect{q}_1}\left(\frac{\partial\vect{g}}{\partial\vect{q}_1}^t\vect{\lambda}\right) & \hdots & \mat{0}_{7\text{x}7} \\\hline
		& \vdots &  & \vdots & \\\hline
		\hdots & \mat{0}_{7\text{x}7} & \hdots &  \frac{\partial}{\partial\vect{q}_2}\left(\frac{\partial\vect{g}}{\partial\vect{q}_2}^t\vect{\lambda}\right) & \hdots \\\hline
		& \vdots &  & \vdots & 
	\end{array}\right]

et s'exprime par :

.. math::
 
	\left\{\begin{array}{ll}
		\frac{\partial\vect{g}_{\vect{q}_1}^t\vect{\lambda}}{\partial\vect{q}_1} = &
		\left[\begin{array}{c|c}
			\mat{0}_{3\text{x}3} & \mat{0}_{3\text{x}4} \\[2ex]\hline
			\mat{0}_{4\text{x}3} &
			- \mat{\chi}_q\left(\lambda_t, G_1A|_1\right)
		\end{array}\right] \\[4ex]
		\frac{\partial\vect{g}_{\vect{q}_2}^t\vect{\lambda}}{\partial\vect{q}_2} = &
		\left[\begin{array}{c|c}
			\mat{0}_{3\text{x}3} & \mat{0}_{3\text{x}4} \\[2ex]\hline
			\mat{0}_{4\text{x}3} &
			\mat{\chi}_q\left(\lambda_t, G_2B|_2\right)
		\end{array}\right]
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
		- \left[\begin{array}{l|l}
			\mat{0}_{2\text{x}3} & \mat{\chi}_1\left(\vect{\ddot p}_1, \vect{G_1A}|_1\right) \\[2ex]\hline
			\mat{0}_{2\text{x}3} & \mat{0}_{2\text{x}4}
		\end{array}\right] \\[4ex]
		\frac{\partial\mat{g}_q\vect{\ddot q}}{\partial\vect{q}_2} =& 
		\left[\begin{array}{l|l}
			\mat{0}_{3\text{x}3} & \mat{\chi}_1\left(\vect{\ddot p}_2, \vect{G_2B}|_2\right) \\[2ex]\hline
			\mat{0}_{2\text{x}3} & \mat{0}_{2\text{x}3}
		\end{array}\right]
	\end{array}\right.

Les contributions aux équations de contrainte sont :math:`\vect{g}` , :math:`\vect{\dot g}` et :math:`\vect{L}` . Les termes :math:`\frac{\partial\vect{g}}{\partial\vect{q}}` , :math:`\frac{\partial\vect{\dot g}}{\partial\vect{\dot q}}` et :math:`\frac{\partial\vect{L}}{\partial\vect{\dot q}}`  sont définis en s'appuyant sur :numref:`Tab. %s  <DerivTabConstrains>` , :math:numref:`Eq. %s  <3DHinge_2S_Jac>` et :math:numref:`Eq. %s  <3DHinge_2S_Jac_Val>`. Les termes restants sont défini ci-après :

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
		- \left[\begin{array}{l|l}
			\mat{0}_{3\text{x}3} & \mat{\chi}_1\left(\vect{\dot p}_1, \vect{G_1A}|_1\right) \\[2ex]\hline
			\mat{0}_{2\text{x}3} & \mat{0}_{2\text{x}4}
		\end{array}\right] \\[4ex]
		\frac{\partial\vect{\dot g}}{\partial\vect{q}_2} =& 
		\left[\begin{array}{l|l}
			\mat{0}_{3\text{x}3} & \mat{\chi}_1\left(\vect{\dot p}_2, \vect{G_2B}|_2\right) \\[2ex]\hline
			\mat{0}_{2\text{x}3} & \mat{0}_{2\text{x}4}
		\end{array}\right]
	\end{array}\right.