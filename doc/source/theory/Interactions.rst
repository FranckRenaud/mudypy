Interactions
============

La cinématique caractérise les équations algébriques qui lient les variables d'état, de notre système, entre-elle. Ces équations sont issues des liaisons parfaites (liaisons cinématiques) qui d'une part vérouillent des degrées de liberté (**ddls**) d'un solide ou entre plusieurs. Pour les **ddls** restant, les liaisons cinématiques permetent un déplacement libre sans apporter de contribution d'effort.

Pour chaque liaison cinématique on défini **ddls** par la représentation suivante :

**[Tx, Ty, Tz, Rx, Ry, Rz]**

Par un 1 on indique un **ddl** free et 0 un **ddl** vérouillé.

On désigne par :

.. hlist::
	:columns: 1
	
	* :math:`A`, :math:`B`, :math:`C`, ... les points impliqués dans une liaison

	* :math:`\vect{p_A}`, :math:`\vect{p_B}`, :math:`\vect{p_C}`, ... les quaternions déffinissant l'orientation des repères co-localisés en chacun des points.

	* Les solides impliqués sont numéroté par :math:`S_0` pour un corps fixe, puis :math:`S_1`, :math:`S_2`, ... pour des corps mobiles.

	* :math:`G_1`, :math:`G_2`, ... désigne les centres de gravité des corps mobiles.

	* :math:`\vect{q}_1`, :math:`\vect{q}_2`, ... désigne les vecteurs d'état en position et orientation des corps mobiles.

	* :math:`\vect{x}_0`, :math:`\vect{x}_1`, ... désigne les positions des centres de gravité des corps.

	* :math:`\vect{p}_1`, :math:`\vect{p}_2`, ... désigne les quaternions des corps mobiles.

	* :math:`\vect{R}_1`, :math:`\vect{R}_2`, ... désigne les matrices de rotation des corps mobiles.

	* :math:`\vect{p}_L0`, :math:`\vect{p}_L1`, :math:`\vect{p}_L2`, ... désigne les quaternions entre les repères, du même corps, principaux et ceux de la liaison.

	* :math:`\vect{R}_L0`, :math:`\vect{R}_L1`, :math:`\vect{R}_L2`, ... désigne les matrice de rotation entre les repères, du même corps, principaux et ceux de la liaison.

Un vecteur :math:`AB` exprimé ainsi est donné dans le repère 0. Exprimé par :math:`AB|_k` est donné dans le repère k.



.. _DerivTabConstrains:

.. csv-table:: Table des dérivé de :math:`\vect{g}`
   :widths: 30, 30, 30, 30

   "", :math:`\vect{g}` , :math:`\vect{\dot g}` , :math:`\vect{\ddot g}` 
   :math:`\frac{\partial}{\partial\vect{q}}` , :math:`\frac{\partial\vect{g}}{\partial\vect{q}} = \mat{g}_q` , , 
   :math:`\frac{\partial}{\partial\vect{\dot q}}` , :math:`\frac{\partial\vect{\dot g}}{\partial\vect{q}} = \mat{\dot g}_q` , :math:`\frac{\partial\vect{\dot g}}{\partial\vect{\dot q}} = \mat{g}_q` ,                      
   :math:`\frac{\partial}{\partial\vect{\ddot q}}` , :math:`\frac{\vect{\partial\ddot g}}{\partial\vect{q}} = \mat{\ddot g}_q` , :math:`\frac{\partial\vect{\ddot g}}{\partial\vect{\dot q}} = 2\mat{\dot g}_q` , :math:`\frac{\vect{\partial\ddot g}}{\partial\vect{\ddot q}} = \mat{g}_q`


.. toctree::
   :maxdepth: 2

   Interaction/Annular
   Interaction/Bushing
   Interaction/BushingNL
   Interaction/Embedding
   Interaction/Equidistance
   Interaction/Hinge
   Interaction/Slider
   Interaction/Spherical
   Interaction/SpringDashpot