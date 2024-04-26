# -*- coding: utf-8 -*-
"""
Created on Wed Mar 15 10:44:00 2024

@author: debarbouillea
"""

import numpy as np
from multicorps.multibody3D._utils3D import rotation_inv
import multicorps.multibody3D as mc
import importlib
importlib.reload(mc)
pi = np.pi

###########################################################################
# Rotation matrix
def rot_z(ang):
    return np.array([[np.cos(ang / 180 * pi), -np.sin(ang / 180 * pi), 0],
                     [np.sin(ang / 180 * pi),  np.cos(ang / 180 * pi), 0],
                     [                    0,                      0, 1]])


def rot_x(ang):
    return np.array([[1,                     0,                      0],
                     [0, np.cos(ang / 180 * pi), -np.sin(ang / 180 * pi)],
                     [0, np.sin(ang / 180 * pi),  np.cos(ang / 180 * pi)]])


###########################################################################
# Model building
###########################################################################
# Definition of points in the galilean frame
pts = mc.Struct()
pts.Ori = np.array([0    ,  0  ,  0   ])
pts.G   = np.array([0.15 , -0.2,  0.1 ])
pts.A0  = np.array([0.2  ,  0.25, 0.15])
pts.P1  = np.array([-0.03, 0.01,  0.05])
pts.P2  = np.array([ 0.05, 0.05,  0.05])
pts.P2_R0 = np.array([ 0.15, -0.25,  0.14])

# Definition of initial speed in the galilean frame
V_t0 = np.array([0.1, 0.3, -0.2])
# Definition of initial attitude in the galilean frame
Rot_1 = rot_z(30)
Rot_2 = rot_x(25)
Rot_3 = rot_z(55)
Rot = Rot_1 @ Rot_2 @ Rot_3

Rot_1 = rot_z(-10)
Rot_2 = rot_x(20)
Rot_3 = rot_z(12)
Rot_loc = Rot_1 @ Rot_2 @ Rot_3
# Initialisation of the model
# ===========================
model = mc.Model()

# Creation of solid 1
# ===================
model.add_solid(tag_S="S1", label="Solid 1", m=1, iy=0.01 / 6 * np.eye(3),
                G_t0=pts.G, u=Rot[0, :], v=Rot[1, :], dq_t0=V_t0)
# New frames added to solid 1
model.solids["S1"].add_frame(tag_F="P1", label="P1", P_t0=pts.P1, p=rotation_inv(Rot_loc))
model.solids["S1"].add_frame(tag_F="P2", label="P2", P_t0=pts.P2)
# Creation of an interaction
# ==========================
model.add_interaction("Bushing_F_1sFix", tag_I="Bush1", label="Bushing 1",
                      tag_S="S1", tag_F="P1", OP_R0=pts.P1, k=150, c=12)
model.add_interaction("Bushing_M_1sFix", tag_I="Bush2", label="Bushing 2",
                      tag_S="S1", tag_F="P1", OP_R0=pts.P1, k=5, c=0.1)
model.add_interaction("Embedding_1sFix", tag_I="Sph1", label="Spherical 2",
                      tag_S="S1", tag_F="P2", OP_R0=pts.P2_R0)

# Time integration
# ================
t0 = 0
tf = 5
dt = 1e-2
r = model.ivp_solve(t0, tf, dt)

# Plot
fig1, ax1 = r.figure_0_trajectory(fig_title='Trajectoire')
r.plot_trajectory(ax1, ["S1"], [["P1", "P2", "G"]])