# -*- coding: utf-8 -*-
"""
Created on Wed Nov 22 00:12:49 2023

@author: renaudf
"""
# import sys
# import time
# from multicorps.multibody3D._utils3D import save_result
import numpy as np
import multicorps.multibody3D as mc
# import importlib
# importlib.reload(mc)

###########################################################################
# Model building example
###########################################################################
# Definition of points in the galilean frame
pts = mc.Struct()
pts.G = np.array([1, 0, 3])
pts.P = np.array([2, 0, 4])

# Initialisation of the model
# ===========================
model = mc.Model()
# model.print_adv = "on"
u = np.array([1, 0, 0])
v = np.array([0, 1, 0])

# Creation of solid 1
# ===================
Iy = 0.001*np.eye(3)
m = 10
model.add_solid(tag_S="S1", label="Solid 1", m=m, iy=Iy, G_t0=pts.G, u=u, v=v)


# New frames added to solid 1
model.add_frame(tag_S="S1", tag_F="P1", label="P1", P_t0=pts.P, u=u, v=v)

# Creation of an interaction
# ==========================
model.add_interaction("Bushing_F_1sFix", tag_I="Bush1", label="Bushing 1",
                      tag_S="S1", tag_F="P1", OP_R0=pts.P, k=10e3, c=10)

# Time integration
# ================
t0 = 0
tf = 5
dt = 1e-2
r = model.ivp_solve(t0, tf, dt, method='RK45')

# Plot
fig1, ax1 = r.figure_0_trajectory(fig_title='Trajectoire2')
r.plot_trajectory(ax1, ["S1"], [["P1", "G"]])

# fig2, ax2 = r.figure_0_position(fig_title='Position 1')
# r.plot_position(ax2, ["S1"], [["P1", "G"]], kind="X")
# r.plot_position(ax2, ["S1"], [["P1", "G"]], kind="Z")

# for saving the result in a binary document

path = r'C:\Users\mathe\OneDrive\Bureau\0 - Code Multicorps\examples'
name_file = 'donnees_test.pkl'
# save_result(r,path,name_file)
