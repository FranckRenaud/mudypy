# -*- coding: utf-8 -*-
"""
Created on Wed Nov 22 00:12:49 2023

@author: renaudf
"""
import numpy as np
# from multicorps.multibody2D import Struct
import mudypy.in2d as mc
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
model.solid_add(tag_S="S1", label="Solid 1", m=10, iy=0.001, G_t0=pts.G, Xs=pts.P - pts.G)
# New frames added to solid 1
model.solids["S1"].frame_add(tag_F="P1", label="P1", P_t0=pts.P, Xs=pts.P - pts.G)
# model.solids["S1"].frame_add(tag_F="Q1", label="Q1", P_t0=pts.A, Xs=pts.P-pts.A)

# Creation of solid 2
# ===================
model.solid_add(tag_S="S2", label="Solid 2", m=20, iy=2, G_t0=pts.A, Xs=pts.P - pts.A)
model.solids["S2"].frame_add(tag_F="P2", label="P2", P_t0=pts.P, Xs=pts.P - pts.A)
model.solids["S2"].frame_add(tag_F="Q 2", label="Q 2", P_t0=pts.P + 1, Xs=pts.P - pts.A)

# Creation of an interaction
# ==========================
model.interaction_add("HingeJoint_1sFix", tag_I="Piv1", label="pivot 1",
                      tag_S="S1", tag_F="P1", OP_R0=pts.P)
model.interaction_add("SpringDashpot_2s", tag_I="Ressort1", label="Ressort 1",
                      tag_S=["S1", "S2"], tag_F=["P1", "P2"])
# model.interaction_add("HingeJoint_1sFix", tag_I="Piv2", label="pivot 2",
#                       tag_S="S2", tag_F="P2", OP_R0=pts.P)

# Time integration
# ================
t0 = 0
tf = 5
dt = 1e-2
r = model.ivp_solve(t0, tf, dt)

# Plot
fig1, ax1 = r.figure_0_trajectory(fig_title='Trajectoire')
r.plot_trajectory(ax1, ["S1", "S2"], [["P1", "G"], ["P2", "Q 2"]])

# fig1, ax1 = r.init_plot_0_position(fig_title='Position 1')
# r.plot_position(ax1, ["S1"], [["P1", "G"]], kind="Z")
# #time.sleep(1)
# fig2, ax2 = r.init_plot_0_position(fig_title='Position 2')
# r.plot_position(ax2, ["S1"], [["P1", "G"]], kind="X")

# fig3, ax3 = r.init_plot_0_angle(fig_title='Angle')
# r.plot_position(ax2, ["S1"], [["P1"]], kind="X")
# r.plot_position(ax, ["S1", "S2"], [["G", "P1"], ["G"]], kind="Z")
# r.plot_position(ax, ["S1", "S2"], [["G", "P1"], ["G"]], kind="Z", b_tag_S="S1", b_tag_F="Q1")

# print(r)
# print(model.matrices.y0)
# print(model.matrices.A)
# print(model.matrices.B)

# model.solids["S1"].properties()
# model.solids["S1"].methods()
# model.properties()
# model.methods()
# i = model.interactions['test']
# i.solids
# i.frames

# r.plot_position(ax, ["S1"], [["G", "P1"]], kind="X")
# r.plot_position(ax, ["S1"], [["G", "P1"]], kind="X", b_tag_S="S1", b_tag_F="Q1")
