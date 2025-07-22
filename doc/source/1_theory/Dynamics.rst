Dynamics
========

Introduction
------------

On souhaite étudier un système mécanique dont on veut prédire le comportement par l'utilisation de filtre de Kalman. L'outil implémenté pour réaliser cette prédiction est construit en python et réalise différent type de prédiction. On décrit ici, l'ensemble de ses méthodes de résolution, la modélisation et les choix que nous avons fait.

Cadre théorique
---------------

Les états du système sont représentés par :math:`\vect{q}` et suivent deux modèles :

* Un modèle d'évolution :
	.. math::
	   :label: EqEvoModel
	   
		\vect{\Phi} (\vect{q}, \vect{\dot q}, \vect{\ddot q}, \vect{u}, t) = \vect{0}
		
* Un modèle d'observation : 
    .. math::
	   :label: EqMesModel
	   
		\vect{\Psi} (\vect{q}, \vect{\dot q}, \vect{\ddot q}, \vect{u}, t) = \vect{y}

Avec :math:`\vect{u}` une commande appliqué au système, :math:`\vect{y}` les observables et t le temps. Le modèle d'évolution, si il est complètement connu, permet de décrire l'évolution de :math:`\vect{q}` au cours du temps. Quand au modèle d'observation, il représente les des mesures de données dépendantes de :math:`\vect{q}` en différents points du système. Ici, l'utilisation d'un filtre de Kalman se fait dans un contexte ou le système est soumis à une excitation qui n'est pas connue en amont de l'étude.

Le modèle d'évolution se caractérise par une équations différentielle qui découle des principe de la dynamique et une équation algébrique qui lie les composantes de :math:`\vect{q}` entre-elles :

.. math::
   :label: EqDynConstr
   
	\left\{
	\begin{array}{ll}
	\vect{0} & = \mat{M} \vect{\ddot q} - \vect{f} \left(\vect{q}, \vect{\dot q}\right) + \mat{G}^t \vect{\lambda}\\[1.5ex]
	\vect{0} & = \vect{g}\left(\vect{q}\right)
	\end{array}
	\right.
	
:math:`\mat{M}, \vect{f}, \vect{g}` et :math:`\mat{G}` sont respectivement la matrice de masse généralisée, les efforts généralisés, la fonction de contrainte et sa jacobienne. La notion de contrainte est directement relié aux équations algébriques. On considère :math:`\vect{q}` comme un état généralisé, du fait que l'on décrit l'état par un autre set de variable que position et angle, ce qui conduit au caractère "généralisé" de :math:`\mat{M}` et :math:`\vect{f}`.

Le système d'équation est construit par concaténation des ddl de chaque solide et chaque interaction qui génère des équations de contraintes (dans :math:`\mat{g}`). On entend par là que pour un solide donné, sa matrice de masse est un bloc dans :math:`\mat{M}`. Il en est de même pour les interactions avec les effort qui occupent des indices contigu dans :math:`\vect{f}`, :math:`\mat{G}` et :math:`\vect{g}`.

Pour le solide d'indice k, on a :

.. math::
    \begin{array}{ccc}
    \mat{M} = \left[\begin{array}{ccc} \ddots &  & 0 \\ & \mat{M}_k & \\ 0 &  & \ddots \end{array}\right]
    & \text{et} &
    \vect{f} = \left\{\begin{array}{c} \vdots \\ \vect{f}_k \\ \vdots \end{array}\right\} 
    \end{array}

Pour l'interaction de contrainte d'indice k, on a :

.. math::
    \begin{array}{ccc}
    \vect{g} = \left\{\begin{array}{c} \vdots \\ \mat{g}_k \\ \vdots \end{array}\right\} 
    & \text{et} &
    \mat{G} = \left[\begin{array}{c} \vdots \\ \mat{G}_k \\ \vdots \end{array}\right]
    \end{array}

Structure de l'implémentation
-----------------------------

La classe :ref:`Model <\_Model>` (:numref:`Fig. %s <FigModel>`) est abstraite, les classes qui héritent de ses attribues correspondent à des types de modélisation (machine tournante, 1D, 2D, 3D, etc...) qui de par leur formulation sont différentes. Ces différences sont notamment le nombre de degrés de liberté (ddl) intrinsèque à un corps rigide, la description du point ou encore de l'orientation. 

Pour chaque type de modélisation on défini des méthodes de classe où chacune d'elle représente une méthode de résolution numérique (IVP, Newmark, Kalamn, etc...). Ces méthodes numériques sont communes aux différentes modélisations et donc déclaré dans la classe :ref:`Model <\_Model>`, néanmoins, une partie du processus reste dépendant de la modélisation et est déclaré dans chacune d'elle. Contrairement à la modélisation 1D et 2D, en 3D la matrice d'inertie est mise à jour à chaque pas de temps. Exprimé dans un repère fixe, elle dépend du temps. Si l'on veut entièrement définir les solveur dans la classe :ref:`Model <\_Model>`, les solveur devront appeler une méthode ``mise_a_jour_matrice_inertie`` dans toutes les classes qui héritent de :ref:`Model <\_Model>`. En 1D et 2D cette méthode ne modifie pas la matrice d'inertie, en 3D si.

.. _FigModel:

.. figure:: Figures/Model.png
   :class: with-border
   :align: center

   Architecture de la class :ref:`Model <\_Model>`.

On parlera de :ref:`Model <\_Model>` la classe du fichier ``_multibody3D`` . Le :ref:`Model <\_Model>` contient des dictionnaires ( **dict** ) de solides et d'interaction. Les solides et interactions sont ajoutés au :ref:`Model <\_Model>` via les méthodes ``add_solid`` et ``add_interaction`` . Aux solides peuvent être associé des repères, la méthode ``add_frame`` permet de lier un repère à un solide.

Les propriétés **Paramètres** permetent de garder stocker des informations sur des constantes et ``info`` des constantes qui caractérise le modèle physique. Actuellement sont défini, l'intensité de la pesanteur :math:`\vect{g}`,  les coefficients de Baumgart ( :math:`\omega_0` et :math:`\xi_0`) et ceux de Newmark ( :math:`\alpha_{New}` et :math:`\beta_{New}`). Ces valeurs sont constantes pendant une simulation mais peuvent être changées à tous autres moments.

La méthode ``build`` initialise les matrices et vecteurs utile pour les solveurs. Elle appelle :

.. hlist::
   :columns: 1
   
   * ``build_solids``
   * ``build_interactions``
   * ``build_initiale_condition``

Ces matrices et vecteurs sont stocké dans ``_matrices`` .

Par la suite on dira que l'on "construit" un élément pour dire que l'on calcul sa valeur et qu'il s'agit d'une quantité accessible (soit une variable implémenté, soit une partie d'une variable) et que l'on "défini" un élément pour dire que l'on créer une variable nul (avec les bonne dimension si c'est une matrice ou un vecteur).