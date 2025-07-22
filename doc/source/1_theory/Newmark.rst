.. _Newmark:

.. _NewmarkSchem:

Méthode de Newmark
==================

Introduction
------------

La philosophie du shéma de Newmark est d'estimer la contribution de l'accélération sur les variations de position et vitesse comme obtenu par moyenne pondéré entre l'accélération à :math:`t=t_n` et :math:`t=t_{n+1}` pour prédire position et vitesse à :math:`t=t_{n+1}`.

.. math::
   :label: EqInitNumAcc
   
	\left\{ \begin{array}{ll}
		 \vect{q}_{n+1} &=  \vect{q}_n + dt\vect{\dot q}_n + \frac{dt^2}{2}\int_{t_n}^{t_{n+1}}\vect{\ddot q}(t)dt \\[2ex]
		\vect{\dot q}_{n+1} &= \qquad\quad\,\vect{\dot q}_{n} + \;\, dt\int_{t_n}^{t_{n+1}} \vect{\ddot q}(t)dt
	\end{array} \right.


.. math::
   :label: Newmark_q_dq
	   
      \left\{\begin{array}{l}
      \displaystyle \vect{q}_{n+1} = \vect{q}_{n} + dt\, \vect{\dot q}_{n} + \left(\frac{1}{2}-\beta\right) dt^2 \vect{\ddot q}_n + \beta \, dt^2 \, \vect{\ddot q}_{n+1}\\[2ex]
      \displaystyle \vect{\dot q}_{n+1} = \vect{\dot q}_{n} + (1-\gamma) \, dt \, \vect{\ddot q}_n + \gamma \, dt\,  \vect{\ddot q}_{n+1} \\
      \end{array}
      \right.

Devient :

.. math::
   :label: EqInitNewAcc
   
	\left\{ \begin{array}{ll}
		 \vect{q}_{n+1} &=  \vect{q}_n + dt\vect{\dot q}_n + dt^2\left(\frac{1}{2} - \beta \right)\vect{\ddot q}_n + dt^2\beta\vect{\ddot q}_{n+1}\\[2ex]
		\vect{\dot q}_{n+1} &= \qquad\quad\,\vect{\dot q}_{n} + \;\, dt\left(1 - \gamma \right) \vect{\ddot q}_n + dt\gamma \vect{\ddot q}_{n+1}
	\end{array} \right.\qquad\qquad\,

De plus, :math:numref:`Eq. %s <EqInitNewAcc>` :math:numref:`Eq. \ %s <Newmark_q_dq>` met un lien de proportionnalité entre :math:`\vect{q}_{n+1}`, :math:`\vect{\dot q}_{n+1}` et :math:`\vect{\ddot q}_{n+1}` que l'on exploite pour piloter les corrections de l'état et de ses dérivés par une variation d'état :math:`\Delta_q`.

.. math::

	\begin{array}{ccc}
		\frac{\partial\vect{\dot q}}{\partial\vect{q}} = \gamma'\mat{I} & \text{et} & \frac{\partial\vect{\ddot q}}{\partial\vect{q}} = \beta'\mat{I}
		\\[2ex]
		\gamma' = \frac{\gamma}{dt\beta} & \text{et} & \beta' = \frac{1}{dt^2\beta}
	\end{array}

Les étapes pour la prédiction des états à :math:`t=t_{n+1}` par le schéma de Newmark sont :

.. hlist::
   :columns: 1
   
   * Initialisation de :math:`\vect{q}_{n+1}^0, \vect{\dot q}_{n+1}^0,  \vect{\ddot q}_{n+1}^0` et :math:`\vect{\lambda}_{n+1}^0` à partir des états à :math:`t=t_n` .
   * Itération de correction sur :math:`\vect{q}_{n+1}^0, \vect{\dot q}_{n+1}^0,  \vect{\ddot q}_{n+1}^0` et :math:`\vect{\lambda}_{n+1}^0` .

Implémentation
--------------

L'initialisation par d'un postula sur :math:`\vect{\ddot q}_{n+1}^0` et :math:`\vect{\lambda}_{n+1}^0` pour initialiser :math:`\vect{q}_{n+1}^0` et :math:`\vect{\dot q}_{n+1}^0`. Ici nous, choisissons le postula de continuité des accélérations. L'initialisation est alors décrite par :math:numref:`Eq. %s <EqInitNewAcc>` et donner par :

.. math::

	\begin{array}{ccccc}
		\vect{X}_{n+1}^0 = \mat{U}_0\vect{X}_n
		& \text{avec} &
		\mat{U}_0 = \left[\begin{array}{rrrr}
			\mat{I}  & dt\mat{I} & dt\mat{I}^2   & \mat{0} \\
			\mat{0} & \mat{I}    & dt\mat{I}\;\, & \mat{0} \\
			\mat{0} & \mat{0}    & \mat{I}  \;\, & \mat{0} \\
			\mat{0} & \mat{0}    & \mat{0}  \;\, & \mat{I}
		\end{array}\right]
		& \text{et} &
		\vect{X} = \left\{\begin{array}{c} \vect{q} \\ \vect{\dot q} \\ \vect{\ddot q} \\ \vect{\lambda} \end{array}\right\}
	\end{array}

On pose :math:`\vect{r}_q` et :math:`\vect{r}_{\lambda}` les résidus de :math:numref:`Eq. %s <EqDynConstr>` et :math:`\vect{r} = \left\{\begin{array}{c} \vect{r}_q \\ \vect{r}_{\lambda} \end{array}\right\}` .
Pour la phase de correction, des itérations de corrections sont appliquées à :math:`\vect{X}` données par :

.. math::

    \vect{X}^{k+1}_{n+1} = \vect{X}^{k}_{n+1} - \mat{U}_1\left(\mat{D}^{k}_{n+1}\right)^{-1}\vect{r}^{k}_{n+1}

On pose :

.. math::

	\begin{array}{ccc}
		\mat{D}^{k}_{n+1} = \frac{\partial\vect{r}}{\partial\vect{X} }\left( \vect{X}^{k}_{n+1} \right)
		& \text{et} & 
		\mat{U}_1 = \left[\begin{array}{rc}
		 \mat{I}        & \mat{0} \\
		 \gamma'\mat{I} & \mat{0} \\
		 \beta'\mat{I}  & \mat{0} \\
		 \mat{0}        & \mat{I} \\
		\end{array}\right]
	\end{array}

Ces itérations s'arrêtent si :math:`\left|\vect{r}\right| < atol` ou si le nombre de correction atteint :math:`max\_step`.

.. _CallNewmark:

.. figure:: Figures/Newmark.png
   :width: 300
   :height: 192
   :class: with-border
   :align: center

   Chaîne de call de ``newmark``.

``newmark`` appel ``_newmark`` pour construire :math:`\mat{D}` et :math:`\vect{r}` et ``newmark`` de :ref:`Interaction <Interaction>` qui pour chaque intéraction, ajoute des éléments à :math:`\vect{F}, \vect{g}, \mat{G}` et :math:`\mat{D}`.
Les entrées de ``_newmark`` de :ref:`Interaction <Interaction>` sont :

.. hlist::
   :columns: 1

   * :math:`t` : Le temps.
   * :math:`y` : Contient :math:`\vect{q}` et :math:`\vect{\dot q}`.
   * :math:`ddy` : Contient :math:`\vect{\ddot q}`.
   * :math:`\lambda` : Les multiplicateurs de Lagrange

En sortie de ``_newmark`` de :ref:`Model <\_Model>` : :math:`\vect{r}` , :math:`\mat{D}` .

Les entrées de ``newmark`` de :ref:`Interaction <Interaction>` sont :

.. hlist::
   :columns: 1

    * t : Le temps.
    * y : Contient :math:`\vect{q}` et :math:`\vect{\dot q}`.
    * $\lambda$ : Les multiplicateurs de Lagrange
    * \_matrices : la propriété de ``Model`` qui contient les vecteurs et matrices pour la résolution numérique.

En sortie de ``newmark`` de :ref:`Interaction <Interaction>` : ``\_matrices``.

:math:`\mat{D}` est construit à partir de plusieurs matrices.

.. math::

    \mat{D} = \left[\begin{array}{cc}
    \beta'\mat{M} - \frac{\partial\vect{f}}{\partial\vect{q}} - \gamma'\frac{\partial\vect{f}}{\partial\vect{\dot q}} + \frac{\partial\mat{G}^t}{\partial\vect{q}}\vect{\lambda} + \frac{\mat{M}}{\vect{q}}\vect{\ddot q} & \mat{G}^t \\[2ex]
    \mat{G} & 0
	\end{array}\right]
