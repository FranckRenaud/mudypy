# -*- coding: utf-8 -*-
"""
Created on Wed Nov 22 00:12:49 2023

@author: renaudf
"""
# import sys
# import time

import numpy as np
import multicorps.multibody2D as mc
import importlib
importlib.reload(mc)

###########################################################################
# Model building example
###########################################################################
# Definition of points in the galilean frame
pts = mc.Struct()
pts.A = np.array([3, 2])
pts.G = np.array([1, 3])
pts.P = np.array([2, 4])

# Initialisation of the model
# ===========================
model = mc.Model()

# Creation of solid 1
# ===================
model.add_solid(tag_S="S1", label="Solid 1", m=1, iy=0.01, G_t0=pts.G, Xs=pts.P-pts.G)
# New frames added to solid 1
model.solids["S1"].add_frame(tag_F="P", label="P", P_t0=pts.P, Xs=pts.P-pts.G)

# Creation of an interaction
# ==========================
model.add_interaction("SpringDashpot_1sFix", tag_I="SD1", label="Spring Dahpot 1",
                      tag_S="S1", tag_F="P", OP_R0=pts.A, k=1e3, c=1e2, L0=0.5)

model.build()
model.properties()
a = model._odefun(0, np.array([1, 2, 3, 0, -1, 12]))
print(a)
# exit()

# Time integration
# ================
t0 = 0
tf = 5
dt = 1e-2
r = model.ivp_solve(t0, tf, dt, method='Radau')#, rtol=1e-3, atol=1e-2)

# Plot
fig1, ax1 = r.figure_0_trajectory(fig_title='Trajectoire')
ax1.plot(pts.A[0], pts.A[1], marker="o", label="A")
r.plot_trajectory(ax1, ["S1"], [["P", "G"]])

fig2, ax2 = r.figure_0_position(fig_title='Position 1')
r.plot_position(ax2, ["S1"], [["P", "G"]], kind="X")
r.plot_position(ax2, ["S1"], [["P", "G"]], kind="Z")
