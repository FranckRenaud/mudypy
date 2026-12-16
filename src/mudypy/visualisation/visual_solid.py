# -*- coding: utf-8 -*-
"""
Created on Mon Dec  8 21:03:18 2025

@author: renaudf
"""

import numpy as np
from .visual_mesh import VisualMesh, array2seq


class VisualSolid(VisualMesh):
    """Classe pour créer et manipuler un repère 3D (x,y,z) avec PyVista"""

    def __init__(self):
        """Initialise un solide 3D sous forme de wireframe."""
        # Initialisation de VisualMesh
        super().__init__()
        self.kind = "solid"
        self.default = True

    def star(self, points):
        self.mesh.points = points
        Nb = points.shape[0]
        liste = np.vstack((np.zeros(Nb), np.arange(Nb)))
        liste = liste.reshape((1, -1), order='F').astype(int)
        self.mesh.lines = array2seq(liste)

    def update(self, points):
        self.mesh.points = points
