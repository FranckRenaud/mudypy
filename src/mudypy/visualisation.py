# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F. Renaud
"""

import time
from dataclasses import dataclass
from typing import Optional
import numpy as np
import pyvista as pv



# @dataclass
# class VisualParams:
#     """Paramètres d'affichage"""
#     color: np.ndarray = np.array([0., 0., 1.])
#     opacity: float = 1.0
#     show_edges: bool = False
#     edge_color: np.ndarray = np.array([0., 0., 0.])
#     line_width: Optional[float] = None
#     rgb: bool = False

# @dataclass
# class Mesh:
#     """Mesh = Géométrie + Paramètres visuels + Métadonnées"""
#     kind: str
#     label: str
#     geometry: Geometry
#     visual: VisualParams
#     scale: float = 1.0
#     point_data: dict = None
#     cell_data: dict = None


# Minimal mesh
points = np.array([
    [0., 0., 0.],
    [1., 0., 0.],
    [1., 1., 0.],
    [0., 1., 0.],
    [0., 0., 1.],
    [1., 0., 1.],
    [1., 1., 1.],
    [0., 1., 1.],
    ])
verts = np.array([1, 0, 1, 1, 1, 2, 1, 3])
lines = np.array([2, 0, 1, 4, 6, 5, 4, 7])
faces = np.array([3, 4, 1, 3, 4, 3, 2, 6, 7])

mesh = pv.PolyData(var_inp=points, verts=verts, lines=lines, faces=faces)
mesh.plot()


@dataclass
class Mesh:
    """
    Data defining a 3D mesh composed of vertices, lines and faces.

    points: a numpy array of points of shape (3,)
    verts:  a numpy array of vertices of shape (1,)
    lines:  a numpy array of lines of shape (1,)
    faces:  a numpy array of faces of shape (1,)

    verts, lines and faces are defined in the padded format of pyvista for
    usage with pyvista.PolyData :
    [ Npoints0, point 0, ..., point N, Npoints1, point 0, ..., point N, ...]
    For example :
    points = np.array([
        [0., 0., 0.],
        [1., 0., 0.],
        [1., 1., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [1., 0., 1.],
        [1., 1., 1.],
        [0., 1., 1.],
        ])
    verts = np.array([1, 0, 1, 1, 1, 2, 1, 3])
    lines = np.array([2, 0, 1, 4, 6, 5, 4, 7])
    faces = np.array([3, 4, 1, 3, 4, 3, 2, 6, 7])
    """
    points: np.ndarray
    verts: Optional[np.ndarray] = None
    lines: Optional[np.ndarray] = None
    faces: Optional[np.ndarray] = None


@dataclass
class VisualParams:
    """
    Class for the parameters of pyvista.Plotter.add_mesh().

    It returns a pyvista.Actor
    see https://docs.pyvista.org/api/plotting/_autosummary/pyvista.plotter.add_mesh
    """
    color: np.ndarray = np.array([0., 0., 1.])
    show_edges: bool = False
    edge_color: np.ndarray = np.array([0., 0., 0.])
    line_width: Optional[float] = None
    point_size: float = 0.5
    opacity: float = 1.0
    render_points_as_spheres: bool = True
    pickable: bool = True

    # If a 2 dimensional array is passed as the scalars, plot those
    # values as RGB(A) colors. rgba is also an accepted alias for this.
    # Opacity (the A) is optional.
    rgb: bool = False

    # Other pyvista parameters :
    # --------------------------
    # ambient = 0. [0. - 1.]
    # diffuse = 1.
    # specular = 0.
    # specular_power [0. - 128.]
    # below_color
    # above_color
    # metallic [0 or 1]
    # roughness [0. - 1.] = [glossy - rough]
    # user_matrixTransformLike, default: np.eye(4)
    #   Matrix passed to the Actor class before rendering.
    #   This affects the actor/rendering only, not the input volume itself.
    #   The user matrix is the last transformation applied to the actor
    #   before rendering. Defaults to the identity matrix.
    # show_vertices
    # edge_opacity


@dataclass
class VisualMesh:
    """VisualMesh = Mesh + VisualParams + Metadata"""

    kind: str = "undefined"

    # Informations about the mesh
    infos: str = "infos"

    # Label to display
    # String label to use when adding a legend to the scene
    # with pyvista.Plotter.add_legend().
    label: str = "label"

    # The name for the added mesh/actor so that it can be easily updated by pyvista.
    # If an actor of this name already exists in the rendering window,
    # it will be replaced by the new actor.
    name: str = ""

    geometry: Mesh
    visual: VisualParams
    scale: float = 1.

    # dictionnaries for displaying fields
    point_data: dict = None
    cell_data: dict = None

    # Colormap for specific case (useful for frames)
    colormap: Optional[np.ndarray] = np.array([
        [255, 0, 0],
        [0, 150, 0],
        [0, 0, 255]
        ])



class Visualizer:
    def __init__(self, title="Visualiseur MuDyPy"):
        self.plotter = pv.Plotter(title=title)
        self._objects = {}  # id(obj) → list of actors

    def add(self, obj):
        """Ajoute n'importe quel objet implémentant get_visual_components()"""
        components = obj.get_visual_components()
        actors = []
        for comp in components:
            actor = self._create_actor(comp)
            actors.append(actor)
        self._objects[id(obj)] = actors

    def update(self, obj):
        """Met à jour un objet déjà ajouté"""
        components = obj.get_visual_components()
        actors = self._objects[id(obj)]
        for actor, comp in zip(actors, components):
            self._update_actor(actor, comp)

    def _create_actor(self, component):
        """Factory: crée l'actor PyVista selon le type"""
        if component['type'] == 'frame':
            # Logique spécifique frame
            ...
        elif component['type'] == 'mesh':
            # Logique spécifique mesh
            ...

    def animate(self, results, fps=30):
        """Anime les résultats d'une simulation"""
        for timestep in results.timesteps:
            # Mettre à jour le modèle avec les données du timestep
            results.model.set_state(timestep)

            # Mise à jour visuelle
            self.update(results.model)
            self.plotter.update()
            time.sleep(1/fps)

    def animate2(self, result, fps=30, interactive=True):
        """
        Anime un Result (simulation temporelle).

        Args:
            result: Instance de Result avec timesteps
            fps: Images par seconde
            interactive: Si True, affiche play/pause/slider
        """
        # Ajouter le modèle initial
        self.add(result.model)

        if interactive:
            self._setup_animation_controls(result, fps)
        else:
            self._simple_animation_loop(result, fps)

    def _simple_animation_loop(self, result, fps):
        self.plotter.show(interactive_update=True)
        for t_idx in range(len(result.timesteps)):
            result.model.set_state(result.timesteps[t_idx])
            self.update(result.model)
            time.sleep(1/fps)


class Repere:
    """Classe pour créer et manipuler un repère 3D (x,y,z) avec PyVista"""

    def __init__(self, scale=1.0, position=np.zeros(3), orientation=np.eye(3), label=""):
        """
        Initialise un repère 3D

        Parameters:
        -----------
        scale : float
            Échelle des flèches
        position : array-like (3,)
            Position du repère [x, y, z]
        orientation : array-like (3, 3) ou None
            Matrice de rotation 3x3. Si None, orientation par défaut (identité)
        label : str
            Texte à afficher à l'origine du repère
        """
        self.scale = scale
        self.position = np.array(position, dtype=float)
        self.orientation = np.array(orientation)
        self.label = label

        # Paramètres visuels des flèches
        self.arrow_params = {
            'tip_length': 0.30,
            'tip_radius': 0.075,
            'tip_resolution': 7,
            'shaft_radius': 0.02,
            'shaft_resolution': 7,
            'scale': self.scale
        }

        # Couleurs par défaut
        self.colors = {'x': 'red', 'y': 'green', 'z': 'blue'}

        # Géométrie de référence (dans le repère local)
        self.mesh_initial = None
        self._create_initial_geometry()

        # Mesh combiné (geometry transformée)
        self.mesh = self.mesh_initial.copy()
        self.actor = None
        self.label_actor = None

    def _create_initial_geometry(self):
        """Crée la géométrie de référence du repère (avant transformation)"""
        # Créer les 3 flèches dans le repère local
        arrow_x = pv.Arrow(start=(0.1, 0, 0), direction=(0.9, 0, 0), **self.arrow_params)
        arrow_y = pv.Arrow(start=(0, 0.1, 0), direction=(0, 0.9, 0), **self.arrow_params)
        arrow_z = pv.Arrow(start=(0, 0, 0.1), direction=(0, 0, 0.9), **self.arrow_params)

        # Ajouter des scalars pour identifier chaque flèche
        arrow_x.cell_data['color_id'] = np.zeros(arrow_x.n_cells) + 0  # Rouge
        arrow_y.cell_data['color_id'] = np.zeros(arrow_y.n_cells) + 1  # Vert
        arrow_z.cell_data['color_id'] = np.zeros(arrow_z.n_cells) + 2  # Bleu

        # Fusionner en un seul mesh
        self.mesh_initial = arrow_x + arrow_y + arrow_z

    def _apply_transformation(self, P, R):
        """Applique la transformation (rotation + translation) au mesh"""

        # Appliquer la rotation
        self.mesh.points = P + (R @ self.mesh_initial.points.T).T

    def add_to_plotter(self, plotter, P, R):
        """
        Ajoute le repère au plotter

        Parameters:
        -----------
        plotter : pv.Plotter
            Le plotter PyVista
        colors : dict, optional
            Dictionnaire des couleurs {'x': 'red', 'y': 'green', 'z': 'blue'}

        Returns:
        --------
        actor : Actor
            L'actor du repère complet
        """

        # Appliquer la transformation
        self._apply_transformation(P, R)

        # Créer un colormap personnalisé pour les 3 couleurs
        color_array = np.array([
            pv.Color(self.colors['x']).float_rgb,
            pv.Color(self.colors['y']).float_rgb,
            pv.Color(self.colors['z']).float_rgb
        ])

        # Mapper les color_id aux couleurs RGB
        colors_rgb = color_array[self.mesh['color_id'].astype(int)]
        self.mesh.cell_data['RGB'] = (colors_rgb * 255).astype(np.uint8)

        # Ajouter le mesh au plotter
        self.actor = plotter.add_mesh(self.mesh, scalars='RGB', rgb=True)

        # Ajouter le label si présent
        self.label_actor = plotter.add_point_labels(
            [P],
            [self.label],
            font_size=20,
            point_size=0,
            shape=None,
            always_visible=True,
            point_color='black'
        )

        return self.actor

    def remove_from_plotter(self, plotter):
        """Supprime le repère du plotter"""
        if self.actor is not None:
            plotter.remove_actor(self.actor)
            self.actor = None
        if self.label_actor is not None:
            plotter.remove_actor(self.label_actor)
            self.label_actor = None

    def visualize(self, P, R):
        """Affiche le repère dans une fenêtre simple"""
        pl = pv.Plotter()
        self.add_to_plotter(pl, P, R)
        pl.show_grid()
        pl.add_axes()
        pl.enable_parallel_projection()
        pl.show(cpos='xz')

def array2seq(arr):
    """
    Convert an array "arr" into a sequence "seq".

    a = np.array (N_element, N_node)
    """
    taille = arr.shape
    Nel = taille[0]
    if arr.ndim == 2:
        Nn = taille[1]
        uns = Nn * np.ones( (Nel, 1), dtype=np.int8 )
        seq = np.concatenate( (uns, arr), axis=1 ).flatten()
    elif arr.ndim == 1:
        uns = np.ones( (Nel, 1), dtype=np.int8 )
        seq = np.concatenate( (uns, arr[:, None]), axis=1 ).flatten()

    return seq


class Geometry:
    def __init__(self):
        self.mesh = None
        self.bounds = None
        self.center = None

    def read_file(self, file):
        # Charge un maillage et retourne un pyvista.Dataset
        self.mesh = pv.read(file)

        # Extract other properties
        self._prop_from_dataset()

    def polyData(self, *args, **kwargs):
        # lines = pv.CellArray.from_regular_cells(lines)
        self.mesh = pv.PolyData(*args, **kwargs)

        # Extract other properties
        self._prop_from_dataset()

    def _prop_from_dataset(self):

        # Return the bounding box of this dataset.
        self.bounds = self.mesh.bounds

        # Return the center of the bounding box.
        self.center = self.mesh.center




# def frame_from_plane(normal):
#     # Normalisation of the normal vector of the plane
#     z = normal / np.linalg.norm(normal)

#     # Construction of a vector in the plane (=orthogonal to the z vector)
#     ind = np.argmax(z)
#     if ind == 0:
#         x = np.array([0, 1, 0])
#     elif ind == 1:
#         x = np.array([0, 0, 1])
#     else:
#         x = np.array([1, 0, 0])
#     x = x - (x @ z) * z
#     x = x / np.linalg.norm(x)

#     # Construction of the second vector of the plane thanks to the cross product
#     y = np.cross(z, x)
#     return x, y, z


# def arrow_mesh(origin, direction):
#     # (x, y, z) frame with vector z colinear to the vector "direction"
#     x, y, z = frame_from_plane(direction)

#     # Some arrow size parameters
#     d1 = 0.75
#     d2 = 0.7
#     dr1 = 0.025
#     dr2 = 0.1

#     # number of points auround the arrow
#     nb = 3

#     # List of vertices for the arrow mesh
#     # Unit circle in the (x, y) plane
#     alpha = np.arange(0, nb) / nb * 2 * np.pi
#     c = np.outer(np.cos(alpha), x)
#     s = np.outer(np.sin(alpha), y)
#     # Points on a circle of the arrow shaft ant tip
#     shaft_bottom  = dr1 * (c + s) + origin
#     shaft_top     = shaft_bottom + d1*z
#     tip_bottom    = dr2 * (c + s) + origin + d2*z
#     tip_point     = origin + direction[np.newaxis, :]
#     # List of vertices
#     vertices = np.concatenate([shaft_bottom, shaft_top, tip_bottom, tip_point])

#     # Connectivity table
#     # Mesh triangles at the bottom of the shaft connec_sb
#     ind_p = np.arange(0, nb)[:, np.newaxis]
#     connec_sb = np.mod( np.concatenate([ind_p, ind_p+1], axis=1), nb)
#     connec_sb = np.concatenate([connec_sb, ind_p+nb], axis=1)
#     # Mesh triangles at the top of the shaft connec_st
#     connec_st = nb + np.mod( np.concatenate([ind_p+1, ind_p], axis=1), nb)
#     connec_st = np.concatenate([connec_st, np.mod(ind_p+1, nb)], axis=1)
#     # Mesh triangles of the tip connec_tip
#     connec_tip = 2*nb + np.mod( np.concatenate([ind_p, ind_p+1], axis=1), nb)
#     connec_tip = np.concatenate([connec_tip, (len(vertices)-1)*np.ones((nb, 1), dtype=int)], axis=1)
#     # Connectivity table
#     faces = np.concatenate([connec_sb, connec_st, connec_tip])
#     faces = np.concatenate([3*np.ones((3*nb, 1), dtype=int), faces], axis=1)
#     return vertices, faces


# class Repere_franck:
#     def __init__(self):
#         # Initialisation of frame position
#         self.q = np.zeros(7)
#         self.q[3] = 1
#         # Creation of the meshes of the 3 arrows composing the 3D frame
#         self._vertices = []
#         # X
#         vertices, faces = arrow_mesh( np.zeros(3), np.array([1, 0, 0]) )
#         self._vertices.append(vertices)
#         ar_x = pv.PolyData(var_inp=vertices, faces=faces)
#         # Y
#         vertices, faces = arrow_mesh( np.zeros(3), np.array([0, 1, 0]) )
#         self._vertices.append(vertices)
#         ar_y = pv.PolyData(var_inp=vertices, faces=faces)
#         # Z
#         vertices, faces = arrow_mesh( np.zeros(3), np.array([0, 0, 1]) )
#         self._vertices.append(vertices)
#         ar_z = pv.PolyData(var_inp=vertices, faces=faces)

#         # Creation of a multi-block
#         self.vertices = self._vertices.copy()
#         blocks = pv.MultiBlock()
#         blocks.append(ar_x, "x")
#         blocks.append(ar_y, "y")
#         blocks.append(ar_z, "z")
#         self.geom = blocks
#         self.mapper = []

#     def scale(self, scale):
#         for ind in range(3):
#             self.vertices[ind] = scale * self._vertices[ind]

#     def add_to_plotter(self, plotter):
#         # Add block to the plotter
#         b_actor, b_mapper = plotter.add_composite(self.geom)
#         # Set colors of the arrows
#         b_mapper.block_attr[1].color = 'r'
#         b_mapper.block_attr[2].color = 'g'
#         b_mapper.block_attr[3].color = 'b'
#         # add mapper to the list
#         self.mapper = b_mapper

#     def plot(self):
#         self.geom.plot()

#     def update(self):
#         for ind in range(3):
#             self.geom[ind].points = self.vertices[ind] + self.q


# def inspect(MyClass):
#     method_list = []
#     prop_list = []
#     # attribute is a string representing the attribute name
#     for attribute in dir(MyClass):
#         # Get the attribute value
#         attribute_value = getattr(MyClass, attribute)
#         # Filter all dunder (__ prefix) methods
#         if attribute.startswith('__') is False:
#             # Check that it is callable
#             if callable(attribute_value):
#                 method_list.append(attribute)
#             else:
#                 prop_list.append(attribute)

#     print("\nMethod list :")
#     for s in method_list:
#         print("- {}".format(s))

#     print("\nProperty list :")
#     for s in prop_list:
#         print("- {}".format(s))

if __name__ == "__main__":

    # Test 1 : Plusieurs repères indépendants avec labels
    print("Test 1 : Création de 3 repères indépendants avec labels")

    pl = pv.Plotter()

    # Repère 1 : à l'origine
    frame1 = Repere(scale=1.0, position=[0, 0, 0], label="O")
    frame1.add_to_plotter(pl, np.zeros(3), np.eye(3))
    pl.show()


    # # Initialisation d'un repère
    # repere = Repere_franck()
    # repere.plot()

    # # Initialisation du Plotter
    # pl = pv.Plotter(shape=(2, 2))
    # fts = 8

    # # Subplot 1
    # pl.subplot(0, 0)
    # pl.add_text("YZ plane")
    # pl.show_grid(xtitle='x', ytitle='y', ztitle='z', font_size=fts)
    # # pl.add_camera_orientation_widget()
    # pl.camera_position = 'yz'
    # pl.enable_parallel_projection()
    # # Ajout du repère au plotter
    # repere.add_to_plotter(pl)

    # # Subplot 2
    # pl.subplot(0, 1)
    # pl.add_text("XZ plane")
    # pl.show_grid(xtitle='x', ytitle='y', ztitle='z', font_size=fts)
    # # pl.add_camera_orientation_widget()
    # pl.camera_position = 'xz'
    # pl.enable_parallel_projection()
    # # Ajout du repère au plotter
    # repere.add_to_plotter(pl)

    # # Subplot 3
    # pl.subplot(1, 0)
    # pl.add_text("iso")
    # pl.show_grid(xtitle='x', ytitle='y', ztitle='z', font_size=fts)
    # pl.add_camera_orientation_widget()
    # # Ajout du repère au plotter
    # repere.add_to_plotter(pl)

    # # Subplot 4
    # pl.subplot(1, 1)
    # pl.add_text("XY plane")
    # pl.show_grid(xtitle='x', ytitle='y', ztitle='z', font_size=fts)
    # # pl.add_camera_orientation_widget()
    # pl.camera_position = 'xy'
    # pl.enable_parallel_projection()
    # # Ajout du repère au plotter
    # repere.add_to_plotter(pl)


    # # Affichage du résultat
    # pl.show(interactive_update=True)
    # q = 2*np.random.rand(3)
    # for ind in range(25):
    #     repere.scale(ind/25)
    #     repere.q = ind/25*q
    #     repere.update()
    #     pl.update()
    #     time.sleep(0.05)
    # # input("Press the <ENTER> key to continue...")
    # pl.close()
