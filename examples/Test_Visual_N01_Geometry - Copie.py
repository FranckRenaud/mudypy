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

points = np.array([[0.,  0.,  0.],
                   [-0.02,  0.,  0.],
                   [0.02,  0.,  0.]])
verts = None
lines = np.array([6., 0., 0., 0., 1., 0., 2.]).astype(int)

# Faces
faces = None


mesh = pv.PolyData(var_inp=points, verts=verts, lines=lines, faces=faces)
mesh.plot()

# rep = md.Geometry()
# rep.polyData(points, lines=lines)
# rep.mesh.plot()
