# -*- coding: utf-8 -*-
"""
Created on Mon Dec  1 16:48:11 2025

@author: renaudf
"""


import numpy as np
import mudypy as md
import pyvista as pv


# Creating a mesh from scratch
# ============================

# Points
# ------

points = np.array([
    [0., 0., 0.],
    [1., 0., 0.],
    [1., 1., 0.],
    [0., 1., 0.],
    [0., 0., 1.],
    [1., 0., 1.],
    [1., 1., 1.],
    [0., 1., 1.],
    [0., 0., 2.],
    [1., 0., 2.],
    [1., 1., 2.],
    [0., 1., 2.],
    [10., 0., 0.],
    [11., 0., 0.],
    [11., 1., 0.],
    [10., 1., 0.],
    [10., 0., 1.],
    [11., 0., 1.],
    [11., 1., 1.],
    [10., 1., 1.],
    [10., 0., 2.],
    [11., 0., 2.],
    [11., 1., 2.],
    [10., 1., 2.]
    ])

# Pyvista offers several ways of giving a connectivity array
#   The most versatile one is with a padded connectivity array
#   This lets you have an arbitrary number of points per line or faces.
#

# Vertex
# ------
verts = md.array2seq( np.arange(len(points)) )

# Lines
# -----

# Lines constituted of 2 points
line_2 = md.array2seq( np.array([[0, 1], [2, 3]]) )
# Lines constituted of 3 points
line_3 = md.array2seq( np.array([[4, 5, 6], [7, 8, 9]]) )
# Lines
lines = np.concatenate( (line_2, line_3) )

# Faces
# -----

# Faces constituted of 3 points
faces_3 = md.array2seq( np.array([[12, 13, 14], [14, 15, 16]]) )
# Lines constituted of 4 points
faces_4 = md.array2seq( np.array([[12, 13, 17, 16], [14, 15, 19, 18]]) )
# Faces
faces = np.concatenate( (faces_3, faces_4) )



mesh = pv.PolyData(var_inp=points, verts=verts, lines=lines, faces=faces)
mesh.plot()

# rep = md.Geometry()
# rep.polyData(points, lines=lines)
# rep.mesh.plot()
