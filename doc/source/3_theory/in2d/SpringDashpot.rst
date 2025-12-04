=============
SpringDashpot
=============


Jacobiennes et matrices tangentes
=================================

Côté vocabulaire, la jacobienne est la dérivée d'une grandeur par rapport aux variables. Le jacobien n'est que le déterminant de la jacobienne. Ici, nous allons dériver par rapport aux variables d'état et par rapport aux paramètres tels que la masse, l'inertie, la raideur, l'amortissement, ...

Les jacobiennes servent à linéariser les équations de la dynamique autour d'un état particulier du système. Cela permet ensuite de faire une analyse aux valeurs propres ou de calculer la prédiction dans un algorithme d'intégration temporel implicite. Les jacobiennes sont également utilisées dans l'algorithme de Kalman étendu.

Position
--------

L'équation~(\ref{eq : matrice de rotation}) donne la matrice de rotation. Sa jacobienne ne dépend que de :math:`\theta`, d'où :

.. math::
   :label: Eq_jac_matrice_rotation
   
   \frac{\partial}{\partial \theta} \left( \mat{R}_{0 \leftarrow S} \right) = \mat{R}_v(\theta)


Dérivons la position d'un point dans le galiléen, pour rappel de l'équation~(\ref{eq : position OP}) :

.. math::
   \vect{OP}^{\mathscr{R}_0} = \vect{OG}^{\mathscr{R}_0} + \mat{R}_{0 \leftarrow S} \vect{GP}^{\mathscr{R}_S}

Alors,

.. math::
   :label: eq : jac - position OP
   
   \frac{\partial}{\partial \vect{q}_S} \left( \vect{OP}^{\mathscr{R}_0} \right) = \left[ \mat{I}_{2 \times 2} \ , \ \mat{R}_v(\theta)\vect{GP}^{\mathscr{R}_S} \right] = \mat{T}_v(S, P)


Notons que

.. math::
   \frac{\partial}{\partial \vect{\dot q}_S} \left( \vect{OP}^{\mathscr{R}_0} \right) = \mat{0}_{2 \times 3}


Vitesse
-------

La jacobienne de la matrice :math:`\mat{R}_v(\theta)` ne dépend que de :math:`\theta` :

.. math::
   \frac{\partial}{\partial \theta} \left( \mat{R}_v \right) = \mat{R}_a(\theta)

Dérivons la vitesse d'un point dans le galiléen, pour rappel de l'équation~(\ref{eq : vitesse OP}) :

.. math::
   \vect{\dot{OP}}^{\mathscr{R}_0} = \vect{\dot{OG}}^{\mathscr{R}_0} + \dot \theta \ \mat{R}_v(\theta) \ \vect{GP}^{\mathscr{R}_S} = \mat{T}_v(S, P) \ \vect{\dot q}_S

Alors, 

.. math::
   :label: eq jac vitesse OP
   
   \frac{\partial}{\partial \vect{q}_S} \left( \vect{\dot{OP}}^{\mathscr{R}_0} \right) = \mat{T}_a(S, P) \qquad \text{et} \qquad \frac{\partial}{\partial \vect{\dot q}_S} \left( \vect{\dot{OP}}^{\mathscr{R}_0} \right) = \mat{T}_v(S, P)

Puissance virtuelle
-------------------

Considérons un torseur d'effort appliqué au point P élément du solide i, cf. équation~(\ref{eq : effort generalise}), tel que :

.. math::
   \left\{ \mathscr{F}_{ext \rightarrow P \in i} \right\}_P = \left\{ \vect{F}_i \ | \ M_i \ \vect{Y} \right\}_P

Soit :math:`\vect{B}_i` le vecteur généralisé qui s'applique sur le solide i. 

.. math::
   \vect{B}_i = \mat{T}_v^t(i,P) \ \vect{F}_i +
   \left\{
   \begin{array}{c}
   0\\ 0\\ 1
   \end{array}
   \right\} M_i


Soient :math:`\vect{q}_j` et :math:`\vect{\dot q}_j` l'état du solide j et sa dérivée temporelle. Ici j est quelconque, il peut être égal à i ou pas. Pour obtenir les sous-matrices de raideur :math:`\mat{K}_{ij}` et d'amortissement :math:`\mat{E}_{ij}`, nous devons dériver le vecteur généralisé :math:`\vect{B}_i` par rapport à :math:`\vect{q}_j` et :math:`\vect{\dot q}_j`. Dans le cas général d'un vecteur :math:`\vect{\xi}` de dimension 3 et valant soit :math:`\vect{q}_j` soit :math:`\vect{\dot q}_j` :

.. math::
   \frac{\partial \vect{B}_i}{\partial \vect{\xi}} = 
   \underbrace{\left[
   \begin{array}{c}
   \mat{0}_{2 \times 3}\\[2ex] \vect{F}_i^t \ \dfrac{\partial }{\partial \vect{\xi}} \left( \mat{R}_v(\theta_i) \ \vect{GP}^{\mathscr{R}_i} \right)
   \end{array}
   \right]}_{= \frac{\partial}{\partial \vect{\xi}} \left[\mat{T}_v^t(i,P)\right] \, \vect{F}_i}
   + \mat{T}_v^t(i,P) \ \frac{\partial \vect{F}_i}{\partial \vect{\xi}}
   +
   \left\{
   \begin{array}{c}
   0\\ 0\\ 1
   \end{array}
   \right\} \frac{\partial M_i}{\partial \vect{\xi}}


Or le terme :math:`\mat{R}_v(\theta_i) \ \vect{GP}^{\mathscr{R}_i}` ne dépend que de :math:`\theta_i`. Ainsi la dérivée de ce terme est non nulle seulement lorsque :math:`\vect{\xi} = \vect{q}_i` :

.. math::
   \left[
   \begin{array}{c}
   \mat{0}_{2 \times 3}\\[2ex] \vect{F}_i^t \ \dfrac{\partial }{\partial \vect{q}_i} \left( \mat{R}_v(\theta_i) \ \vect{GP}^{\mathscr{R}_i} \right)
   \end{array}
   \right]
   = \mat{I}_{\theta\theta} \ \left(\vect{F}_i^t \ \mat{R}_a(\theta_i) \ \vect{GP}^{\mathscr{R}_i}\right) \qquad \text{avec} \qquad
   \mat{I}_{\theta\theta} = \left[
   \begin{array}{ccc}
   0 & 0 & 0 \\
   0 & 0 & 0 \\
   0 & 0 & 1 \\
   \end{array}
   \right]


En utilisant le symbole de kronecker :math:`\delta_{ij}`, la dérivée des efforts généralisés vaut :

.. math::
   :label: eq : jac q - B
   
   \mat{K}_{ij} = \frac{\partial \vect{B}_i}{\partial \vect{q}_j} =
   \delta_{ij} \ \mat{I}_{\theta\theta} \ \left( \vect{F}_i^t \ \mat{R}_a(\theta_i) \ \vect{GP}^{\mathscr{R}_i} \right)
   +
   \mat{T}_v^t(i,P) \ \frac{\partial \vect{F}_i}{\partial \vect{q}_j}
   +
   \left\{
   \begin{array}{c}
   0\\ 0\\ 1
   \end{array}
   \right\} \frac{\partial M_i}{\partial \vect{q}_j}


.. math::
   :label: eq : jac dq - B
   
   \mat{E}_{ij} = \frac{\partial \vect{B}_i}{\partial \vect{\dot q}_j} = \mat{T}_v^t(i,P) \frac{\partial \vect{F}_i}{\partial \vect{\dot q}_j}
   + \left\{
   \begin{array}{c}
   0\\ 0\\ 1
   \end{array}
   \right\} \frac{\partial M_i}{\partial \vect{\dot q}_j}


Par exemple, dans le cas de la pesanteur,

.. math::
   \vect{F}_i = \left\{
   \begin{array}{c}
   0 \\
   - m g
   \end{array}
   \right\}
   \quad , \quad
   M_i = 0
   \quad , \quad
   \vect{GP}^{\mathscr{R}_i} = \vect{0}
   \quad \text{et} \quad
   \vect{B}_{pesanteur} = \vect{B}_i = \left\{
   \begin{array}{c}
   0 \\
   - m g \\
   0
   \end{array}
   \right\}


.. math::
   \frac{\partial \vect{B}_i}{\partial \vect{q}_j} = \frac{\partial \vect{B}_i}{\partial \vect{\dot q}_j} = \mat{0}_{3 \times 3}


Effort d'un ressort et d'un amortisseur entre 2 solides
-------------------------------------------------------

Soit un système ressort/amortisseur tel que défini par les équations~(\ref{eq : vecteur directeur}), (\ref{eq : elongation et vitesse}) et (\ref{eq : force ressort amortisseur}). Ce ressort lie le point :math:`P_i` du solide i au point :math:`P_j` du solide j. Il ne produit pas de couple :math:`M_i` aux points d'application. Selon le principe d'action/réaction, la force appliquée par le solide j sur le solide i est opposée à la force appliquée par le solide i sur le solide j, ce que l'on note : :math:`\vect{F}_{j \rightarrow i} = + \vect{F}_i = - \vect{F}_{j \rightarrow i} = -\vect{F}_j`. La linéarisation de ces efforts par rapport à la position et à la vitesse fait apparaitre les matrices de raideur :math:`\mat{K}` et d'amortissement :math:`\mat{E}`. Ici, elles sont restreintes aux ddls des solides i et j. Les équations~(\ref{eq : jac q - B}) et (\ref{eq : jac dq - B}) permettent d'écrire :

.. math::
   :label: eq : K
   
   \begin{array}{l}
   \mat{K} = \left[
   \begin{array}{cc}
   + \mat{T}_v^t(i,P_i) \ \dfrac{\partial \vect{F}_i}{\partial \vect{q}_i}
   & + \mat{T}_v^t(i,P_i) \ \dfrac{\partial \vect{F}_i}{\partial \vect{q}_j} \\[3em]
   - \mat{T}_v^t(j,P_j) \ \dfrac{\partial \vect{F}_i}{\partial \vect{q}_i}
   & - \mat{T}_v^t(j,P_j) \ \dfrac{\partial \vect{F}_i}{\partial \vect{q}_j}
   \end{array}
   \right] \\[1em]
   \hspace{2cm}
   +
   \left[
   \begin{array}{cc}
   \mat{I}_{\theta\theta} \ \left( \vect{F}_i^t \ \mat{R}_a(\theta_i) \ \vect{GP_i}^{\mathscr{R}_i} \right)
   & \mat{0}_{3 \times 3} \\[3em]
   \mat{0}_{3 \times 3}
   & - \mat{I}_{\theta\theta} \ \left( \vect{F}_i^t \ \mat{R}_a(\theta_j) \ \vect{GP_j}^{\mathscr{R}_j} \right)
   \end{array}
   \right]
   \end{array}


.. math::
   :label: eq : E
   
   \mat{E} = \left[
   \begin{array}{cc}
   + \mat{T}_v^t(i,P_i) \ \dfrac{\partial \vect{F}_i}{\partial \vect{\dot q}_i}
   & + \mat{T}_v^t(i,P_i) \ \dfrac{\partial \vect{F}_i}{\partial \vect{\dot q}_j} \\[3em]
   - \mat{T}_v^t(j,P_j) \ \dfrac{\partial \vect{F}_i}{\partial \vect{\dot q}_i}
   & - \mat{T}_v^t(j,P_j) \ \dfrac{\partial \vect{F}_i}{\partial \vect{\dot q}_j}
   \end{array}
   \right]


Ainsi, les expressions de :math:`\mat{K}` et :math:`\mat{E}` nécessitent de calculer les dérivées de :math:`\vect{F}_i` par rapport aux vecteurs :math:`\vect{q}_i`, :math:`\vect{q}_j`, :math:`\vect{\dot q}_i` et :math:`\vect{\dot q}_j`. L'effort :math:`\vect{F}_i` dépend également de paramètres qui définissent la loi de comportement. Ces paramètres sont concaténés dans le vecteur :math:`\vect{\kappa}`. Jusqu'à présent, ce vecteur ne contenait que les constantes :math:`l_0`, :math:`k` et :math:`c` et nous avions un effort :math:`f(\vect{\kappa}, l, \dot l) = k \ (l-l_0) + c \ \dot l`. Considérons maintenant que l'effort dépend de manière non-linéaire de l'élongation :math:`l - l_0` et de la vitesse d'élongation :math:`\dot l` par la fonction :math:`f(\vect{\kappa}, l, \dot l)`. 

.. math::
   \vect{F}_i = f(\vect{\kappa}, l, \dot l) \ \vect{u}
   \qquad \text{avec} \qquad l = \|\vect{P_iP_j}\|
   \quad \text{,} \quad \dot l = \vect{u}^t \ \dot{\vect{P_iP_j}}^{\mathscr{R}_0}
   \quad \text{et} \quad \vect{u} = \frac{\vect{P_iP_j}}{\|\vect{P_iP_j}\|}


En pratique, la loi de comportement :math:`f(\vect{\kappa}, l, \dot l)` peut être définie soit analytiquement soit par une fonction linéaire par morceaux (loi tabulée). La dérivée de l'effort par rapport à la loi de comportement vaut :

.. math::
   \frac{\partial \vect{F}_i}{\partial \vect{\kappa}} = \vect{u} \ \frac{\partial f}{\partial \vect{\kappa}}

Le vecteur :math:`\vect{\kappa}` ne dépend pas de l'état :math:`\vect{q}` ou de la vitesse :math:`\vect{\dot q}`. De manière générale, la dérivée de l'effort par rapport à un vecteur :math:`\vect{\xi}` (valant soit :math:`\vect{q}` soit :math:`\vect{\dot q}`) vaut :

.. math::
   \frac{\partial \vect{F}_i}{\partial \vect{\xi}} = \vect{u} \ \underbrace{\frac{\partial f}{\partial l}}_{k} \ \frac{\partial l}{\partial \vect{\xi}} + \vect{u} \ \underbrace{\frac{\partial f}{\partial \dot l}}_{c} \ \frac{\partial \dot l}{\partial \vect{\xi}} + f \ \frac{\partial \vect{u}}{\partial \vect{\xi}} 


Commençons par dériver la longueur :math:`l = \|\vect{P_iP_j}\|`. Elle dépend uniquement du vecteur d'état :math:`\vect{q}`.

.. math::
   \frac{\partial l}{\partial \vect{q}} = \frac{\partial}{\partial \vect{q}} \left( \vect{P_iP_j}^t \ \vect{P_iP_j} \right)^{1/2} = \frac{1}{2} \left( \vect{P_iP_j}^t \ \vect{P_iP_j} \right)^{-1/2} \ 2 \ \vect{P_iP_j}^t \left(\frac{\partial}{\partial \vect{q}} \vect{P_iP_j} \right) = \vect{u}^t \ \frac{\partial}{\partial \vect{q}} \vect{P_iP_j}

Dérivons maintenant le vecteur directeur :math:`\vect{u}`. Il dépend uniquement de l'état :math:`\vect{q}`.

.. math::
   \left\{
   \begin{array}{rl}
   \displaystyle \frac{\partial \vect{u}}{\partial \vect{q}} & \displaystyle = \frac{\partial}{\partial \vect{q}} \left( \frac{\vect{P_iP_j}}{\|\vect{P_iP_j}\|} \right) \\[1em]
   & \displaystyle = \frac{1}{\|\vect{P_iP_j}\|} \ \frac{\partial}{\partial \vect{q}} \ \vect{P_iP_j} + \vect{P_iP_j} \ \frac{\partial}{\partial \vect{q}} \left( \frac{1}{\|\vect{P_iP_j}\|} \right)\\[1em]
   & \displaystyle = \frac{1}{\|\vect{P_iP_j}\|} \ \frac{\partial \vect{P_iP_j}}{\partial \vect{q}} - \frac{1}{2} \vect{P_iP_j} \ \left( \vect{P_iP_j}^t \ \vect{P_iP_j} \right)^{-3/2} \ 2 \ \vect{P_iP_j}^t \left( \frac{\partial}{\partial \vect{q}} \vect{P_iP_j} \right)\\[1em]
   & \displaystyle = \frac{1}{\|\vect{P_iP_j}\|} \left( \mat{I} - \vect{u} \  \vect{u}^t \right)  \frac{\partial}{\partial \vect{q}} \vect{P_iP_j}
   \end{array}
   \right.

Enfin, dérivons la vitesse de variation de longueur :math:`\dot l = \vect{u}^t \ \dot{\vect{P_iP_j}}`. Elle dépend à la fois du vecteur d'état :math:`\vect{q}` et de la vitesse :math:`\vect{\dot q}`.

.. math::
   \frac{\partial \dot l}{\partial \vect{q}} = \vect{u}^t \ \frac{\partial \dot{\vect{P_iP_j}}}{\partial \vect{q}} + \dot{\vect{P_iP_j}}^t \ \frac{\partial \vect{u}}{\partial \vect{q}}
   \qquad \text{et} \qquad
   \frac{\partial \dot l}{\partial \vect{\dot q}} = \vect{u}^t \ \frac{\partial \dot{\vect{P_iP_j}}}{\partial \vect{\dot q}} 


Les trois équations précédentes requièrent de préciser les dérivées de :math:`\vect{P_iP_j}` et :math:`\dot{\vect{P_iP_j}}` par rapport aux vecteurs :math:`\vect{q}_i`, :math:`\vect{q}_j`, :math:`\vect{\dot q}_i` et :math:`\vect{\dot q}_j`. Grâce aux équations~(\ref{eq : jac - position OP}) et (\ref{eq : jac - vitesse OP}), nous avons :

.. math::
   \left\{
   \begin{array}{l}
   \displaystyle \frac{\partial \vect{P_iP_j}^{\mathscr{R}_0}}{\partial \vect{q}_i} = - \mat{T}_v(i, P_i)\\[3ex]
   \displaystyle \frac{\partial \vect{P_iP_j}^{\mathscr{R}_0}}{\partial \vect{q}_j} = + \mat{T}_v(j, P_j)
   \end{array}
   \right.
   \qquad
   \left\{
   \begin{array}{l}
   \displaystyle \frac{\partial \vect{\dot{P_iP_j}}^{\mathscr{R}_0}}{\partial \vect{q}_i} = - \mat{T}_a(i, P_i) \\[3ex]
   \displaystyle \frac{\partial \vect{\dot{P_iP_j}}^{\mathscr{R}_0}}{\partial \vect{q}_j} = + \mat{T}_a(j, P_j)
   \end{array}
   \right.
   \qquad
   \left\{
   \begin{array}{l}
   \displaystyle \frac{\partial \vect{\dot{P_iP_j}}^{\mathscr{R}_0}}{\partial \vect{\dot q}_i} = - \mat{T}_v(i, P_i)\\[3ex]
   \displaystyle \frac{\partial \vect{\dot{P_iP_j}}^{\mathscr{R}_0}}{\partial \vect{\dot q}_j} = + \mat{T}_v(j, P_j)
   \end{array}
   \right. 


Ainsi, les dérivées du vecteur directeur :math:`\vect{u}` et de la longueur :math:`l = \|\vect{P_iP_j}\|` valent :

.. math::
   \left\{
   \begin{array}{l}
   \displaystyle \frac{\partial \vect{u}}{\partial \vect{q}_i} = - \frac{1}{\|\vect{P_iP_j}\|} \left( \mat{I} - \vect{u} \  \vect{u}^t \right) \mat{T}_v(i, P_i)\\[3ex]
   \displaystyle \frac{\partial \vect{u}}{\partial \vect{q}_j} = + \frac{1}{\|\vect{P_iP_j}\|} \left( \mat{I} - \vect{u} \  \vect{u}^t \right) \mat{T}_v(j, P_j)    \end{array}
   \right.
   \qquad \text{et} \qquad
   \left\{
   \begin{array}{l}
   \displaystyle \frac{\partial l}{\partial \vect{q}_i} = - \vect{u}^t \ \mat{T}_v(i, P_i)\\[3ex]
   \displaystyle \frac{\partial l}{\partial \vect{q}_j} = + \vect{u}^t \ \mat{T}_v(j, P_j)
   \end{array}
   \right.

Les dérivées de la vitesse de variation de longueur :math:`\dot l = \vect{u}^t \ \dot{\vect{P_iP_j}}` valent :

.. math::
   \left\{
   \begin{array}{l}
   \displaystyle \frac{\partial \dot l}{\partial \vect{q}_i} = - \vect{u}^t \ \mat{T}_a(i, P_i) - \frac{\vect{\dot{P_iP_j}}^t}{\|\vect{P_iP_j}\|} \left( \mat{I} - \vect{u} \  \vect{u}^t \right) \mat{T}_v(i, P_i)\\[3ex]
   \displaystyle \frac{\partial \dot l}{\partial \vect{q}_j} = + \vect{u}^t \ \mat{T}_a(j, P_j) + \frac{\vect{\dot{P_iP_j}}^t}{\|\vect{P_iP_j}\|} \left( \mat{I} - \vect{u} \  \vect{u}^t \right) \mat{T}_v(j, P_j)
   \end{array}
   \right.
   \qquad \text{et} \qquad
   \left\{
   \begin{array}{l}
   \displaystyle \frac{\partial \dot l}{\partial \vect{\dot q}_i} = - \vect{u}^t \ \mat{T}_v(i, P_i)\\[3ex]
   \displaystyle \frac{\partial \dot l}{\partial \vect{\dot q}_j} = + \vect{u}^t \ \mat{T}_v(j, P_j)
   \end{array}
   \right.


Finalement, nous pouvons exprimer les matrices de raideur :math:`\mat{K}` et d'amortissement :math:`\mat{E}`.

.. math::
   \mat{K} = \left[
   \begin{array}{cc}
   \mat{K}_{ii} & \mat{K}_{ij}\\
   \mat{K}_{ji} & \mat{K}_{jj}\\
   \end{array}
   \right]
   \qquad \text{et} \qquad
   \mat{E} = \left[
   \begin{array}{cc}
   \mat{E}_{ii} & \mat{E}_{ij}\\
   \mat{E}_{ji} & \mat{E}_{jj}\\
   \end{array}
   \right]

Notons :

.. math::
   \left\{
   \begin{array}{l}
   \displaystyle \mat{\zeta}_{i,i} = \mat{T}_v^t(i,P_i) \ \vect{u} \ \vect{u}^t \ \mat{T}_v(i, P_i)\\[3ex]
   \displaystyle \mat{\nu}_{i,i} = \mat{T}_v^t(i,P_i) \ \vect{u} \ \vect{u}^t \ \mat{T}_a(i, P_i)
   \end{array}
   \right.
   \qquad
   \left\{
   \begin{array}{l}
   \displaystyle \mat{\gamma}_{i,i} = \mat{T}_v^t(i,P_i) \ \vect{u} \ \frac{\vect{\dot{P_iP_j}}^t}{\|\vect{P_iP_j}\|} \left( \mat{I} - \vect{u} \  \vect{u}^t \right) \mat{T}_v(i, P_i)\\[3ex]
   \displaystyle \mat{\mu}_{i,i} = \mat{T}_v^t(i,P_i) \ \frac{1}{\|\vect{P_iP_j}\|} \left( \mat{I} - \vect{u} \  \vect{u}^t \right) \mat{T}_v(i, P_i)
   \end{array}
   \right.


.. math::
   \left\{
   \begin{array}{l}
   \displaystyle \mat{\zeta}_{i,j} = \mat{T}_v^t(i,P_i) \ \vect{u} \ \vect{u}^t \ \mat{T}_v(j, P_j)\\[3ex]
   \displaystyle \mat{\nu}_{i,j} = \mat{T}_v^t(i,P_i) \ \vect{u} \ \vect{u}^t \ \mat{T}_a(j, P_j)
   \end{array}
   \right.
   \qquad
   \left\{
   \begin{array}{l}
   \displaystyle \mat{\gamma}_{i,j} = \mat{T}_v^t(i,P_i) \ \vect{u} \ \frac{\vect{\dot{P_iP_j}}^t}{\|\vect{P_iP_j}\|} \left( \mat{I} - \vect{u} \  \vect{u}^t \right) \mat{T}_v(j, P_j)\\[3ex]
   \displaystyle \mat{\mu}_{i,j} = \mat{T}_v^t(i,P_i) \ \frac{1}{\|\vect{P_iP_j}\|} \left( \mat{I} - \vect{u} \  \vect{u}^t \right) \mat{T}_v(j, P_j)
   \end{array}
   \right.


.. math::
   \left\{
   \begin{array}{l}
   \displaystyle \mat{\zeta}_{j,i} = \mat{T}_v^t(j, P_j) \ \vect{u} \ \vect{u}^t \ \mat{T}_v(i, P_i)\\[3ex]
    \displaystyle \mat{\nu}_{j,i} = \mat{T}_v^t(j, P_j) \ \vect{u} \ \vect{u}^t \ \mat{T}_a(i, P_i)
   \end{array}
   \right.
   \qquad
   \left\{
   \begin{array}{l}
   \displaystyle \mat{\gamma}_{j,i} = \mat{T}_v^t(j, P_j) \ \vect{u} \ \frac{\vect{\dot{P_iP_j}}^t}{\|\vect{P_iP_j}\|} \left( \mat{I} - \vect{u} \  \vect{u}^t \right) \mat{T}_v(i, P_i)\\[3ex]
   \displaystyle \mat{\mu}_{j,i} = \mat{T}_v^t(j, P_j) \ \frac{1}{\|\vect{P_iP_j}\|} \left( \mat{I} - \vect{u} \  \vect{u}^t \right) \mat{T}_v(i, P_i)
   \end{array}
   \right.


.. math::
   \left\{
   \begin{array}{l}
   \displaystyle \mat{\zeta}_{j,j} = \mat{T}_v^t(j, P_j) \ \vect{u} \ \vect{u}^t \ \mat{T}_v(j, P_j)\\[3ex]
   \displaystyle \mat{\nu}_{j,j} = \mat{T}_v^t(j, P_j) \ \vect{u} \ \vect{u}^t \ \mat{T}_a(j, P_j)
   \end{array}
   \right.
   \qquad
   \left\{
   \begin{array}{l}
   \displaystyle \mat{\gamma}_{j,j} = \mat{T}_v^t(j, P_j) \ \vect{u} \ \frac{\vect{\dot{P_iP_j}}^t}{\|\vect{P_iP_j}\|} \left( \mat{I} - \vect{u} \  \vect{u}^t \right) \mat{T}_v(j, P_j)\\[3ex]
   \displaystyle \mat{\mu}_{j,j} = \mat{T}_v^t(j, P_j) \ \frac{1}{\|\vect{P_iP_j}\|} \left( \mat{I} - \vect{u} \  \vect{u}^t \right) \mat{T}_v(j, P_j)
   \end{array}
   \right.


.. math::
   :label: eq : K2
   
   \left\{
   \begin{array}{rl}
   \mat{K}_{ii} & \displaystyle = - \frac{\partial f}{\partial l} \ \mat{\zeta}_{i,i} - \frac{\partial f}{\partial \dot l} \ \mat{\nu}_{i,i} - \frac{\partial f}{\partial \dot l} \ \mat{\gamma}_{i,i} - f \ \mat{\mu}_{i,i} + \mat{I}_{\theta\theta} \ \left( \vect{F}_i^t \ \mat{R}_a(\theta_i) \ \vect{GP_i}^{\mathscr{R}_i} \right)
   \\[3ex]
   \mat{K}_{ij} & \displaystyle = + \frac{\partial f}{\partial l} \ \mat{\zeta}_{i,j} + \frac{\partial f}{\partial \dot l} \ \mat{\nu}_{i,j} + \frac{\partial f}{\partial \dot l} \ \mat{\gamma}_{i,j} + f \ \mat{\mu}_{i,j}
   \\[3ex]
   \mat{K}_{ji} & \displaystyle = + \frac{\partial f}{\partial l} \ \mat{\zeta}_{j,i} + \frac{\partial f}{\partial \dot l} \ \mat{\nu}_{j,i} + \frac{\partial f}{\partial \dot l} \ \mat{\gamma}_{j,i} + f \ \mat{\mu}_{j,i}
   \\[3ex]
   \mat{K}_{jj} & \displaystyle = - \frac{\partial f}{\partial l} \ \mat{\zeta}_{j,j} - \frac{\partial f}{\partial \dot l} \ \mat{\nu}_{j,j} - \frac{\partial f}{\partial \dot l} \ \mat{\gamma}_{j,j} - f \ \mat{\mu}_{j,j} - \mat{I}_{\theta\theta} \ \left( \vect{F}_i^t \ \mat{R}_a(\theta_j) \ \vect{GP_j}^{\mathscr{R}_j} \right)
   \end{array}\right.


.. math::
   :label: eq : E2
   
   \left\{
   \begin{array}{rl}
   \mat{E}_{ii} & \displaystyle = - \frac{\partial f}{\partial \dot l} \ \mat{\zeta}_{i,i}
   \\[1ex]
   \mat{E}_{ij} & \displaystyle = + \frac{\partial f}{\partial \dot l} \ \mat{\zeta}_{i,j}
   \\[1ex]
   \mat{E}_{ji} & \displaystyle = + \frac{\partial f}{\partial \dot l} \ \mat{\zeta}_{j,i}
   \\[1ex]
   \mat{E}_{jj} & \displaystyle = - \frac{\partial f}{\partial \dot l} \ \mat{\zeta}_{j,j}
   \end{array}\right.


