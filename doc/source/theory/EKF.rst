Extended Kalman Filter
======================

Introduction
------------

On souhaite étudier un système mécanique dont on veut prédire le comportement par l'utilisation de filtre de Kalman. L'outil implémenté pour réaliser cette prédiction est construit en python et réalise différent type de prédiction. On décrit ici, l'ensemble de ses méthodes de résolution, la modélisation et les choix que nous avons fait.

Cadre théorique
---------------

Les états du système sont représentés par :math:`\vect{q}` et suivent deux modèles :

* Un modèle d'évolution :
	.. math::
		\vect{\Phi} (\vect{q}, \vect{\dot q}, \vect{\ddot q}, \vect{u}, t) = \vect{0}
		
* Un modèle d'observation : 
    .. math::
		\vect{\Psi} (\vect{q}, \vect{\dot q}, \vect{\ddot q}, \vect{u}, t) = \vect{y}

Avec :math:`\vect{u}` une commande appliqué au système, :math:`\vect{y}` les observables et t le temps. Le modèle d'évolution, si il est complètement connu, permet de décrire l'évolution de :math:`\vect{q}` au cours du temps. Quand au modèle d'observation, il représente les des mesures de données dépendantes de :math:`\vect{q}` en différents points du système. Ici, l'utilisation d'un filtre de Kalman se fait dans un contexte ou le système est soumis à une excitation qui n'est pas connue en amont de l'étude.

Le modèle d'évolution se caractérise par une équations différentielle qui découle des principe de la dynamique et une équation algébrique qui lie les composantes de :math:`\vect{q}` entre-elles :

.. math::
	\left\{
	\begin{array}{ll}
	\vect{0} & = \mat{M} \vect{\ddot q} - \vect{f} \left(\vect{q}, \vect{\dot q}\right) + \mat{G}^t \vect{\lambda}\\[1.5ex]
	\vect{0} & = \vect{g}\left(\vect{q}\right)
	\end{array}
	\right.
	
$\MatMasseGen, \EffortGen, \Contr$ et $\JacContr$ sont respectivement la matrice de masse généralisée, les efforts généralisés, la fonction de contrainte et sa jacobienne. La notion de contrainte est directement relié aux équations algébriques. On considère :math:`\vect{q}` comme un état généralisé, du fait que l'on décrit l'état par un autre set de variable que position et angle, ce qui conduit au caractère "généralisé" de $\MatMasseGen$ et $\EffortGen$.\\

Le système d'équation est construit par concaténation des ddl de chaque solide et chaque interaction qui génère des équations de contraintes (dans $\Contr$). On entend par là que pour un solide donné, sa matrice de masse est un bloc dans $\MatMasseGen$. Il en est de même pour les interactions avec les effort qui occupent des indices contigu dans $\EffortGen$, $\JacContr$ et $\Contr$.\\

Pour le solide d'indice k, on a :
\begin{equation}
    \agencer{ccc}{
    \MatMasseGen = \Matrice{ccc}{ \ddots &  & 0 \\ & \MatMasseGen_k & \\ 0 &  & \ddots } 
    & \text{et} &
    \EffortGen = \Vecteur{ \vdots \\ \EffortGen_k \\ \vdots } 
    }
\end{equation}
Pour l'interaction de contrainte d'indice k, on a :
\begin{equation}
    \agencer{ccc}{
    \Contr = \Vecteur{ \vdots \\ \Contr_k \\ \vdots } 
    & \text{et} &
    \JacContr = \Matrice{c}{ \vdots \\ \JacContr_k \\ \vdots } 
    }
\end{equation}

\section{Structure de l'implémentation}
La classe \class{\_Model} (\autoref{fig: class_model}) est abstraite, les classes qui héritent de ses attribues correspondent à des types de modélisation (machine tournante, 1D, 2D, 3D, etc...) qui de par leur formulation sont différentes. Ces différences sont notamment le nombre de degrés de liberté (ddl) intrinsèque à un corps rigide, la description du point ou encore de l'orientation. 

Pour chaque type de modélisation on défini des méthodes de classe où chacune d'elle représente une méthode de résolution numérique (IVP, Newmark, Kalamn, etc...). Ces méthodes numériques sont communes aux différentes modélisations et donc déclaré dans la classe \class{\_Model}, néanmoins, une partie du processus reste dépendant de la modélisation et est déclaré dans chacune d'elle\footnote{Contrairement à la modélisation 1D et 2D, en 3D la matrice d'inertie est mise à jour à chaque pas de temps. Exprimé dans un repère fixe, elle dépend du temps.}\footnote{Si l'on veut entièrement définir les solveur dans la classe \class{\_Model}, les solveur devront appeler une méthode \method{mise\_a\_jour\_matrice\_inertie}() dans toutes les classes qui héritent de \class{\_Model}. En 1D et 2D cette méthode ne modifie pas la matrice d'inertie, en 3D si.}.
\begin{figure}[h!]
    \centering
    \includegraphics[width=0.9\linewidth]{Figures/Model.png}
    \caption{Class model}
    \label{fig: class_model}
\end{figure}

On parlera de \class{Model} la classe du fichier \file{\_multibody3D}. Le \class{Model} contient des dictionnaires (\key{dict}) de solides et d'interaction. Les solides et interactions sont ajoutés au \class{Model} via les méthodes \method{add\_solid}() et \method{add\_interaction}(). Aux solides peuvent être associé des repères, la méthode \method{add\_frame}() permet de lier un repère à un solide.

La propriété \propri{Paramètre} permet de garder stocker des informations sur des constantes et \propri{info} des constantes qui caractérise le modèle physique. Actuellement sont défini, l'intensité de la pesanteur $\grav$,  les coefficients de Baumgart ($\pulsBaum$ et $\amoBaum$) et ceux de Newmark ($\alpNew$ et $\betaNew$). Ces valeurs sont constantes pendant une simulation mais peuvent être changées à tous autres moments.

La méthode \method{build}() initialise les matrices et vecteurs utile pour les solveurs. Elle appelle \method{build\_solids}(), \method{build\_interactions}() et \method{build\_initiale\_condition}(). Ces matrices et vecteurs sont stocké dans \propri{\_matrices}.\\

Par la suite on dira que l'on "construit" un élément pour dire que l'on calcul sa valeur et qu'il s'agit d'une quantité accessible (soit une variable implémenté, soit une partie d'une variable) et que l'on "défini" un élément pour dire que l'on créer une variable nul (avec les bonne dimension si c'est une matrice ou un vecteur).