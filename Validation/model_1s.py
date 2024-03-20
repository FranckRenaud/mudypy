# -*- coding: utf-8 -*-
"""
Created on Wed Mar 15 10:44:00 2023

@author: debarbouillea
"""

import numpy as np
import multicorps.multibody3D as mc
import importlib
importlib.reload(mc)
pi = np.pi

###########################################################################
# Model building
###########################################################################
# Definition of points in the galilean frame
pts = mc.Struct()
pts.Ori = np.array([0    ,  0  ,  0   ])
pts.G   = np.array([0.15 , -0.2,  0.1 ])
pts.A0  = np.array([2    ,  3  , -1   ])
pts.P1  = np.array([-0.03, 0.01,  0.05])
# Definition of initial speed in the galilean frame
V_t0 = np.array([0.1, 0.3, -0.2])
# Definition of initial attitude in the galilean frame
Rot_1 = np.array([[np.cos(30 / 180 * pi), -np.sin(30 / 180 * pi), 0],
                  [np.sin(30 / 180 * pi),  np.cos(30 / 180 * pi), 0],
                  [                    0,                      0, 1]])
Rot_2 = np.array([[1,                     0,                      0],
                  [0, np.sin(25 / 180 * pi),  np.cos(25 / 180 * pi)],
                  [0, np.cos(25 / 180 * pi), -np.sin(25 / 180 * pi)]])
Rot_3 = np.array([[np.cos(55 / 180 * pi), -np.sin(55 / 180 * pi), 0],
                  [np.sin(55 / 180 * pi),  np.cos(55 / 180 * pi), 0],
                  [                    0,                      0, 1]])
Rot = Rot_1 * Rot_2 * Rot_3
# Initialisation of the model
# ===========================
model = mc.Model()

# Creation of solid 1
# ===================
model.add_solid(tag_S="S1", label="Solid 1", m=1, iy=0.01 / 6 * np.eye(3),
                G_t0=pts.G, u=Rot[:, 0], v=Rot[:, 1], dq_t0=V_t0)
# New frames added to solid 1
model.solids["S1"].add_frame(tag_F="P1", label="P1", P_t0=pts.P1, )

# Creation of an interaction
# ==========================
model.add_interaction("HingeJoint_1sFix", tag_I="Piv1", label="pivot 1",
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
