# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F. Renaud
"""

import numpy as np
import time
import pyvista as pv


def frame_from_plane(normal):
    # Normalisation of the normal vector of the plane
    z = normal / np.linalg.norm(normal)

    # Construction of a vector in the plane (=orthogonal to the z vector)
    ind = np.argmax(z)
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
    # (x, y, z) frame with vector z colinear to the vector "direction"
    x, y, z = frame_from_plane(direction)

    # Some arrow size parameters
    d1 = 0.75
    d2 = 0.7
    dr1 = 0.025
    dr2 = 0.1

    # number of points auround the arrow
    nb = 3

    # List of vertices for the arrow mesh
    # Unit circle in the (x, y) plane
    alpha = np.arange(0, nb) / nb * 2 * np.pi
    c = np.outer(np.cos(alpha), x)
    s = np.outer(np.sin(alpha), y)
    # Points on a circle of the arrow shaft ant tip
    shaft_bottom  = dr1 * (c + s) + origin
    shaft_top     = shaft_bottom + d1*z
    tip_bottom    = dr2 * (c + s) + origin + d2*z
    tip_point     = origin + direction[np.newaxis, :]
    # List of vertices
    vertices = np.concatenate([shaft_bottom, shaft_top, tip_bottom, tip_point])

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
    connec_tip = np.concatenate([connec_tip, (len(vertices)-1)*np.ones((nb, 1), dtype=int)], axis=1)
    # Connectivity table
    faces = np.concatenate([connec_sb, connec_st, connec_tip])
    faces = np.concatenate([3*np.ones((3*nb, 1), dtype=int), faces], axis=1)
    return vertices, faces


class Frame_3D:
    def __init__(self):
        # Initialisation of frame position
        self.q = np.zeros(7)
        self.q[3] = 1
        # Creation of the meshes of the 3 arrows composing the 3D frame
        self._vertices = []
        # X
        vertices, faces = arrow_mesh( np.zeros(3), np.array([1, 0, 0]) )
        self._vertices.append(vertices)
        ar_x = pv.PolyData(var_inp=vertices, faces=faces)
        # Y
        vertices, faces = arrow_mesh( np.zeros(3), np.array([0, 1, 0]) )
        self._vertices.append(vertices)
        ar_y = pv.PolyData(var_inp=vertices, faces=faces)
        # Z
        vertices, faces = arrow_mesh( np.zeros(3), np.array([0, 0, 1]) )
        self._vertices.append(vertices)
        ar_z = pv.PolyData(var_inp=vertices, faces=faces)

        # Creation of a multi-block
        self.vertices = self._vertices.copy()
        blocks = pv.MultiBlock()
        blocks.append(ar_x, "x")
        blocks.append(ar_y, "y")
        blocks.append(ar_z, "z")
        self.geom = blocks
        self.mapper = []

    def scale(self, scale):
        for ind in range(3):
            self.vertices[ind] = scale * self._vertices[ind]

    def add_to_plotter(self, plotter):
        # Add block to the plotter
        b_actor, b_mapper = plotter.add_composite(self.geom)
        # Set colors of the arrows
        b_mapper.block_attr[1].color = 'r'
        b_mapper.block_attr[2].color = 'g'
        b_mapper.block_attr[3].color = 'b'
        # add mapper to the list
        self.mapper = b_mapper

    def plot(self):
        self.geom.plot()

    def update(self):
        for ind in range(3):
            self.geom[ind].points = self.vertices[ind] + self.q


def inspect(MyClass):
    method_list = []
    prop_list = []
    # attribute is a string representing the attribute name
    for attribute in dir(MyClass):
        # Get the attribute value
        attribute_value = getattr(MyClass, attribute)
        # Filter all dunder (__ prefix) methods
        if attribute.startswith('__') is False:
            # Check that it is callable
            if callable(attribute_value):
                method_list.append(attribute)
            else:
                prop_list.append(attribute)

    print("\nMethod list :")
    for s in method_list:
        print("- {}".format(s))

    print("\nProperty list :")
    for s in prop_list:
        print("- {}".format(s))

if __name__ == "__main__":
    # Initialisation d'un repère
    repere = Frame_3D()
    repere.plot()
    
    # Initialisation du Plotter
    pl = pv.Plotter(shape=(2, 2))
    fts = 8
    
    # Subplot 1
    pl.subplot(0, 0)
    pl.add_text("YZ plane")
    pl.show_grid(xtitle='x', ytitle='y', ztitle='z', font_size=fts)
    # pl.add_camera_orientation_widget()
    pl.camera_position = 'yz'
    pl.enable_parallel_projection()
    # Ajout du repère au plotter
    repere.add_to_plotter(pl)
    
    # Subplot 2
    pl.subplot(0, 1)
    pl.add_text("XZ plane")
    pl.show_grid(xtitle='x', ytitle='y', ztitle='z', font_size=fts)
    # pl.add_camera_orientation_widget()
    pl.camera_position = 'xz'
    pl.enable_parallel_projection()
    # Ajout du repère au plotter
    repere.add_to_plotter(pl)
    
    # Subplot 3
    pl.subplot(1, 0)
    pl.add_text("iso")
    pl.show_grid(xtitle='x', ytitle='y', ztitle='z', font_size=fts)
    pl.add_camera_orientation_widget()
    # Ajout du repère au plotter
    repere.add_to_plotter(pl)
    
    # Subplot 4
    pl.subplot(1, 1)
    pl.add_text("XY plane")
    pl.show_grid(xtitle='x', ytitle='y', ztitle='z', font_size=fts)
    # pl.add_camera_orientation_widget()
    pl.camera_position = 'xy'
    pl.enable_parallel_projection()
    # Ajout du repère au plotter
    repere.add_to_plotter(pl)
    
    
    # Affichage du résultat
    pl.show(interactive_update=True)
    q = 2*np.random.rand(3)
    for ind in range(25):
        repere.scale(ind/25)
        repere.q = ind/25*q
        repere.update()
        pl.update()
        time.sleep(0.05)
    # input("Press the <ENTER> key to continue...")
    pl.close()
    
    # # Exemple de merge de maillage
    # mesh = pv.Arrow(start=(0.0, 0.0, 0.0), direction=(1.0, 0.0, 0.0),
    #                 tip_length=0.3, tip_radius=0.1, tip_resolution=25,
    #                 shaft_radius=0.025, shaft_resolution=25, scale=None)
    # mesh.points += np.array([0.0, 0.1, 0.1])
