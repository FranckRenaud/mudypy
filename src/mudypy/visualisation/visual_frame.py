# -*- coding: utf-8 -*-
"""
Created on Fri Dec  5 20:57:23 2025

@author: renaudf
"""

import numpy as np
from .visual_mesh import VisualMesh, array2seq


def rgb3_custom():
    """Produce a colormap of 3 colors : red, green, blue."""
    return np.array([
        [255, 0, 0],
        [0, 150, 0],
        [0, 0, 255]
        ])

def frame_from_plane(normal):
    # Normalisation of the normal vector of the plane
    z = normal / np.linalg.norm(normal)

    # Construction of a vector in the plane (=orthogonal to the z vector)
    ind = np.argmax(z)  # ind = indice of the biggest value in z
    if ind == 0:
        x = np.array([0, 1, 0])
    elif ind == 1:
        x = np.array([0, 0, 1])
    else:
        x = np.array([1, 0, 0])
    x = x - (x @ z) * z
    x = x / np.linalg.norm(x)

    # Construction of the second vector of the plane thanks to the cross product
    y = np.cross(z, x)
    return x, y, z


def arrow_mesh(origin, direction):
    """Mesh an arrow of length = 1."""
    # (x, y, z) frame with vector z colinear to the vector "direction"
    x, y, z = frame_from_plane(direction)

    # Some arrow size parameters
    d1 = 0.75    # Shaft length
    d2 = 0.7     # distance of the bottom of the tip from the origin
    dr1 = 0.025  # Shaft radius
    dr2 = 0.075    # Tip radius

    # number of points around the arrow
    nb = 4  # Tip and shaft resolution

    # List of vertices for the arrow mesh
    # Unit circle in the (x, y) plane
    alpha = np.arange(0, nb) / nb * 2 * np.pi
    c = np.outer(np.cos(alpha), x)
    s = np.outer(np.sin(alpha), y)
    # Points on a circle of the arrow shaft ant tip
    shaft_bottom  = dr1 * (c + s) + origin
    shaft_top     = shaft_bottom + d1*z
    tip_bottom    = dr2 * (c + s) + origin + d2*z
    tip_point     = origin + z[np.newaxis, :]
    # List of vertices
    vertices = np.concatenate([shaft_bottom, shaft_top, tip_bottom, tip_point])
    n_points = vertices.shape[0]

    # Connectivity table
    # Mesh triangles at the bottom of the shaft connec_sb
    ind_p = np.arange(0, nb)[:, np.newaxis]
    connec_sb = np.mod( np.concatenate([ind_p, ind_p+1], axis=1), nb)
    connec_sb = np.concatenate([connec_sb, ind_p+nb], axis=1)
    # Mesh triangles at the top of the shaft connec_st
    connec_st = nb + np.mod( np.concatenate([ind_p+1, ind_p], axis=1), nb)
    connec_st = np.concatenate([connec_st, np.mod(ind_p+1, nb)], axis=1)
    # Mesh triangles of the tip connec_tip
    connec_tip = 2*nb + np.mod( np.concatenate([ind_p, ind_p+1], axis=1), nb)
    connec_tip = np.concatenate([connec_tip, (n_points-1)*np.ones((nb, 1), dtype=int)], axis=1)
    # Connectivity table
    faces = np.concatenate([connec_sb, connec_st, connec_tip])
    n_cells = faces.shape[0]
    return vertices, faces, n_points, n_cells


class VisualFrame(VisualMesh):
    """Classe pour créer et manipuler un repère 3D (x,y,z) avec PyVista"""

    def __init__(self):
        """
        Initialise un repère 3D

        Parameters:
        -----------
        scale : float
        """
        # Initialisation de VisualMesh
        super().__init__()
        self.kind = "frame"

        # Création du maillage des fleches du repère
        self.colormap = rgb3_custom()
        self._create_initial_geometry()



    def _create_initial_geometry(self):
        """Crée la géométrie de référence du repère (avant transformation)"""
        # Créer les 3 flèches dans le repère local
        vertices_x, faces_x, n_points_x, n_cells_x = arrow_mesh( np.array([0.1,  0. , 0. ]), np.array([1., 0., 0.]) )
        vertices_y, faces_y, n_points_y, n_cells_y = arrow_mesh( np.array([0. ,  0.1, 0. ]), np.array([0., 1., 0.]) )
        vertices_z, faces_z, n_points_z, n_cells_z = arrow_mesh( np.array([0. ,  0. , 0.1]), np.array([0., 0., 1.]) )
        self.mesh.points = np.concat( (vertices_x, vertices_y, vertices_z) ) * 0.9
        faces_y += n_points_x
        faces_z += n_points_x + n_points_y
        self.mesh.faces = array2seq( np.concat( (faces_x, faces_y, faces_z) ) )

        # Ajouter des scalars pour identifier chaque flèche : x=0, y=1 et z=2
        color_id_x = np.zeros(n_cells_x) + 0  # Rouge
        color_id_y = np.zeros(n_cells_y) + 1  # Vert
        color_id_z = np.zeros(n_cells_z) + 2  # Bleu
        self.cell_data['color_id'] = np.concat( (color_id_x, color_id_y, color_id_z) )

        # Couleur de chaque flèche
        self.cell_data['rgb'] = self.colormap[self.cell_data['color_id'].astype(int)]
