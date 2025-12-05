# -*- coding: utf-8 -*-
"""
Created on Fri Dec  5 20:54:55 2025

@author: renaudf
"""

from dataclasses import dataclass, field
from typing import Optional
import numpy as np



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
    points: np.ndarray = field(default_factory=lambda: np.array([0., 0., 0.]))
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
    color: np.ndarray = field(default_factory=lambda: np.array([0., 0., 1.]))


    show_edges: bool = False
    edge_color: np.ndarray = field(default_factory=lambda: np.array([0., 0., 0.]))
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
    name: str = "name"

    mesh: Mesh = field(default_factory=Mesh)
    param: VisualParams = field(default_factory=VisualParams)
    scale: float = 1.

    # dictionnaries for displaying fields
    point_data: dict = field(default_factory = lambda: {})
    cell_data: dict = field(default_factory = lambda: {})

    # Colormap for specific case (useful for frames)
    colormap: Optional[np.ndarray] = None
