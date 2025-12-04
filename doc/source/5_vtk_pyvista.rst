===========================================
Architecture d’une animation avec VTK
===========================================

VTK utilise une architecture en couches où chaque objet a une responsabilité
spécifique dans la chaîne :

::

    +------------------+
    | vtkPolyData      |  <-- Données géométriques
    +------------------+
              |
         (Mapper)
              |
    +------------------+
    | vtkActor         |  <-- Transformations, style
    +------------------+
              |
         (Renderer)
              |
    +------------------+
    | vtkRenderer      |  <-- Caméra, lumières
    +------------------+
              |
         (Window)
              |
    +------------------+
    | vtkRenderWindow  |
    +------------------+
              |
        (Interactor)
              |
    +------------------------------+
    | vtkRenderWindowInteractor    |
    +------------------------------+
              |
           Timer
              |
         Callback

----------------------------------------------
Objets de données : ``vtkPolyData`` et autres
----------------------------------------------

Les *data objects* contiennent la géométrie brute sans aucune notion d’affichage.

Exemples :

- ``vtkPolyData`` : points + polygones (STL, OBJ…)
- ``vtkUnstructuredGrid`` : maillages éléments finis
- ``vtkImageData`` : images 2D/3D
- ``vtkPoints`` : tableau de coordonnées
- ``vtkCellArray`` : connectivité (triangles, quads)

Dans ton code, chaque solide est représenté par::

    body.mesh         # un pv.PolyData encapsulant un vtkPolyData
    body.base_mesh    # copie de référence

Ces objets contiennent uniquement :

- les coordonnées des sommets
- la connectivité
- les données scalaires (stress, couleurs, contraintes)

Aucune transformation ou information graphique.

-------------------------------------------
Les mappers : conversion Data → Graphique
-------------------------------------------

Le *mapper* est chargé de convertir les données géométriques en primitives
prêtes à être dessinées par la carte graphique.

Exemples :

- ``vtkPolyDataMapper``
- ``vtkDataSetMapper``
- ``vtkVolumeMapper``

Un mapper gère notamment :

- le shading (Phong, Gouraud…)
- la couleur
- l’opacité
- l’affichage filaire ou surfacique

Avec PyVista, tu ne les vois pas directement, mais ils sont créés automatiquement
par::

    actor = plotter.add_mesh(body.mesh)

Ce qui correspond en VTK pur à::

    mapper = vtk.vtkPolyDataMapper()
    mapper.SetInputData(polydata)

-------------------------------------------
Les actors : objets graphiques
-------------------------------------------

Un ``vtkActor`` représente un objet visible dans la scène.  
Il contient :

- un mapper
- une matrice de transformation (position, rotation, scale)
- les propriétés graphiques (couleur, opacité, ombrage)

En VTK pur::

    actor = vtk.vtkActor()
    actor.SetMapper(mapper)
    actor.SetPosition(0, 0, 0)
    actor.SetOrientation(0, 45, 0)

Dans ton code, les acteurs sont créés par::

    actor = self.plotter.add_mesh(body.mesh)

Ce sont **eux** que l’on déplace dans une animation (sauf en cas de déformation
réelle du mesh).

-------------------------------------------
Les renderers : une scène 3D complète
-------------------------------------------

Un renderer contient :

- une liste d’actors
- une caméra
- des lumières
- un fond
- les paramètres d’affichage

Exemple VTK::

    renderer = vtk.vtkRenderer()
    renderer.AddActor(actor)
    renderer.SetBackground(1, 1, 1)

Dans ton code::

    self.plotter.renderer

Chaque ``Plotter`` PyVista crée au moins un renderer.

-------------------------------------------
La fenêtre de rendu : ``vtkRenderWindow``
-------------------------------------------

La fenêtre est le conteneur affiché à l’écran.  
Elle contient un ou plusieurs renderers.

En VTK::

    window = vtk.vtkRenderWindow()
    window.AddRenderer(renderer)

Dans PyVista::

    self.plotter.window

-------------------------------------------
Interacteur : gestion clavier/souris
-------------------------------------------

C’est l’objet qui gère :

- les interactions souris
- les clics
- les touches clavier
- le zoom
- le déplacement de la caméra

En VTK::

    interactor = vtk.vtkRenderWindowInteractor()
    interactor.SetRenderWindow(window)

Dans PyVista::

    self.plotter.iren

-------------------------------------------
Animation avec Timer + Callback
-------------------------------------------

VTK ne fournit pas d’animation automatique.  
Il faut utiliser un *timer* qui déclenche un callback régulièrement.

Exemple VTK::

    interactor.AddObserver("TimerEvent", callback)
    interactor.CreateRepeatingTimer(16)  # ~60 FPS

À chaque tick :

1. on modifie les positions / rotations des actors
2. on met à jour la scène
3. on redessine

Dans ton code, PyVista simplifie l’API::

    self.timer_id = iren.CreateRepeatingTimer(int(self.timestep*1000))

Puis::

    iren.AddObserver("TimerEvent", lambda obj, event: self._timer_tick())



-------------------------------------------
Exemple minimal d’animation VTK pur
-------------------------------------------

Voici un exemple simple montrant une sphère en rotation :

.. code-block:: python

    import vtk

    sphere = vtk.vtkSphereSource()
    sphere.Update()

    mapper = vtk.vtkPolyDataMapper()
    mapper.SetInputData(sphere.GetOutput())

    actor = vtk.vtkActor()
    actor.SetMapper(mapper)

    renderer = vtk.vtkRenderer()
    renderer.AddActor(actor)

    window = vtk.vtkRenderWindow()
    window.AddRenderer(renderer)

    interactor = vtk.vtkRenderWindowInteractor()
    interactor.SetRenderWindow(window)

    def timer_callback(obj, event):
        actor.RotateY(2)
        window.Render()

    interactor.AddObserver("TimerEvent", timer_callback)
    interactor.CreateRepeatingTimer(16)

    interactor.Start()

-------------------------------------------
Correspondance avec ton code
-------------------------------------------

- ``CADBody.mesh`` -> ``vtkPolyData``
- ``add_mesh`` -> crée un ``vtkPolyDataMapper`` et un ``vtkActor``
- ``plotter.renderer`` -> ``vtkRenderer``
- ``plotter.window`` -> ``vtkRenderWindow``
- ``plotter.iren`` -> ``vtkRenderWindowInteractor``
- ``_timer_tick`` -> callback d’animation

À chaque frame :

1. calcul des mouvements
2. mise à jour des coordonnées du mesh ou de la matrice de l’actor
3. ``render()`` pour redessiner
