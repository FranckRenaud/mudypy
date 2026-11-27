# -*- coding: utf-8 -*-
"""
Created on Wed Nov 22 00:12:49 2023

@author: renaudf
"""
# import sys
# import time

import numpy as np
import mudypy.in2d as mc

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
model.solid_add(tag_S="S1", label="Solid 1", m=10, iy=0.001, G_t0=pts.G, Xs=pts.P-pts.G)
# New frames added to solid 1
model.solids["S1"].frame_add(tag_F="P1", label="P1", P_t0=pts.P, Xs=pts.P-pts.G)

# Creation of an interaction
# ==========================
model.interaction_add("HingeJoint_1sFix", tag_I="Piv1", label="pivot 1",
                      tag_S="S1", tag_F="P1", OP_R0=pts.P)

# Time integration
# ================
t0 = 0
tf = 5
dt = 1e-2
r = model.ivp_solve(t0, tf, dt)

# Plot
fig1, ax1 = r.figure_0_trajectory(fig_title='Trajectoire')
r.plot_trajectory(ax1, ["S1"], [["P1", "G"]])

print("")
s = model.solids["S1"]
s.properties()
