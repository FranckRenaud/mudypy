.. _CAEKF:

Constrained, Augmented and Extended Kalman Filter
=================================================

Le filtre de Kalman augmenté étendu et contraint ( :ref:`CAE-KF <CAEKF>` ) est une variante du filtre de Kalman (**KF**). Elle permet de traiter des problèmes d'estimation dans un contexte non-linéaire, avec des variables d'état liées par des relations algébriques tout en estimant des paramètres modèle en dehors des états du système.

La structure initiale du **KF** est organisé en 2 phases :

.. hlist::
   :columns: 1

   * prédiction:
	.. math::

		\left\{\begin{array}{ll}
			\vect{\overline{X}}_{n+1} &= \vect{\phi}\left( \vect{\hat{X}}_n \right)\\
			\mat{\overline{P}}_{n+1} &= \mat{F}\mat{\hat{P}}_n\mat{F}^t + \mat{Q}
		\end{array}\right.
		
   * correction mesure :
	.. math::

		\left\{\begin{array}{ll}
			\vect{\hat{X}}_{n+1}^{nc} &= \vect{\overline{X}}_{n+1} + \mat{K}\vect{z}\\
			\mat{\hat{P}}_{n+1}^{nc} &= \left(\mat{I} - \mat{K}\mat{H}\right) \mat{\overline{P}}_{n+1}
		\end{array}\right.

Innovation :
	.. math::

		\left\{\begin{array}{ll}
			\vect{z} &= \vect{y} - \vect{\overline{y}}_{n+1} \\[2ex]
			\mat{S} &= \mat{H}\mat{\overline{P}}_{n+1}\mat{H}^t + \mat{R} \\[2ex]
			\mat{K} &= \mat{\overline{P}}_{n+1}\mat{H}^t\mat{S}^{-1}
		\end{array}\right.

.. math::

	\mat{F} = \frac{\partial\vect{\alpha}}{\partial\vect{X}}

.. math::

	\mat{H} &= \frac{\partial\vect{h}}{\partial\vect{X}}




correction contrainte:

.. math::

    \mat{\Gamma} = \mat{\hat{P}}_{n+1}^{nc}\mat{G}^t\left( \mat{G}\mat{\hat{P}}_{n+1}^{nc}\mat{G}^t \right)^{-1}

.. math::

	\left\{\begin{array}{ll}
		\vect{r} &= \vect{g} \left(\vect{\hat{X}}_{n+1}^{nc}\right) \\[2ex]
		\vect{\hat{X}}_{n+1} &= \vect{\hat{X}}_{n+1}^{nc} - \mat{\Gamma}\vect{r}\\[2ex]
		\mat{\hat{P}}_{n+1} &= \left(\mat{I} - \mat{\Gamma}\mat{G}\right) \mat{\hat{P}}_{n+1}^{nc}
	\end{array}\right.