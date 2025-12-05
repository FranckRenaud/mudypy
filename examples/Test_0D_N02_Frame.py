# -*- coding: utf-8 -*-
"""
Created on Wed Dec  3 18:41:00 2025

@author: renaudf
"""

import numpy as np
import mudypy as md
import mudypy.in2d as m2
import pyvista as pv

# f = md.Repere()

# pl = pv.Plotter()
# m = pv.PolyData(f.mesh.points, faces=f.mesh.faces)
# m.cell_data['rgb'] = f.cell_data['rgb']
# pl.add_mesh(m, scalars='rgb', rgb=True)
# pl.show_grid()
# pl.add_axes()
# pl.enable_parallel_projection()
# pl.show(cpos='xz')


vi = md.Visualizer(title="test")
f = m2.Frame()
vi.add(f)
vi.show()
