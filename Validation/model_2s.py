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
pts.A1  = np.array([0.15,  0.15, 0.15])
pts.A2  = np.array([0.202, -0.095,  0.158])
pts.P1  = np.array([-0.03, 0.01,  0.05])
pts.P2  = np.array([ 0.05, 0.05,  0.05])

pts.G1   = np.array([ 0.15, -0.2,  0.1])

pts.G2   = np.array([ 0, -0.1,   0.2])

# Definition of initial speed in the galilean frame
V_t0 = np.array([0.1, 0.3, -0.2])
# Definition of initial attitude in the galilean frame
Rot_1 = rot_z(30)
Rot_2 = rot_x(25)
Rot_3 = rot_z(55)
Rot1 = Rot_1 @ Rot_2 @ Rot_3

Rot_1 = rot_z(-10)
Rot_2 = rot_x(45)
Rot_3 = rot_z(-31)
Rot2 = Rot_1 @ Rot_2 @ Rot_3
# Initialisation of the model
# ===========================
model = mc.Model()

# Creation of solid 1
# ===================
model.add_solid(tag_S="S1", label="Solid 1", m=1, iy=0.01 / 6 * np.eye(3),
                G_t0=pts.G1, u=Rot1[0, :].copy(), v=Rot1[1, :].copy(), dq_t0=V_t0.copy())
model.add_solid(tag_S="S2", label="Solid 2", m=1.2, iy=0.012 / 6 * np.eye(3),
                G_t0=pts.G2, u=Rot2[0, :].copy(), v=Rot2[1, :].copy(), dq_t0=V_t0.copy())
# New frames added to solid 1

Rot_1 = rot_z(-10)
Rot_2 = rot_x(20)
Rot_3 = rot_z(12)
Rot_loc = Rot_1 @ Rot_2 @ Rot_3
model.add_frame(tag_S="S1", tag_F="A1", label="A1", P_t0=pts.A1, u=Rot_loc[0,:], v=Rot_loc[1,:])
model.add_frame(tag_S="S1", tag_F="A2", label="A2", P_t0=pts.A2)

Rot_1 = rot_z(23)
Rot_2 = rot_x(-14)
Rot_3 = rot_z(71)
Rot_loc = Rot_1 @ Rot_2 @ Rot_3
model.add_frame(tag_S="S1", tag_F="P1", label="P1", P_t0=pts.P1, u=Rot_loc[0,:], v=Rot_loc[1,:])
model.add_frame(tag_S="S1", tag_F="P2", label="P2", P_t0=pts.P2)

Rot_1 = rot_z(106)
Rot_2 = rot_x(-62)
Rot_3 = rot_z(-52)
Rot_loc = Rot_1 @ Rot_2 @ Rot_3
model.add_frame(tag_S="S2", tag_F="P1", label="P1", P_t0=pts.P1, u=Rot_loc[0,:], v=Rot_loc[1,:])
model.add_frame(tag_S="S2", tag_F="P2", label="P2", P_t0=pts.P2)
# Creation of an interaction
# ==========================
model.add_interaction("Bushing_F_1sFix", tag_I="Bush11", label="Bushing 11",
                      tag_S="S1", tag_F="A1", OP_R0=pts.A1, k=150, c=12)
model.add_interaction("Bushing_M_1sFix", tag_I="Bush12", label="Bushing 12",
                      tag_S="S1", tag_F="A1", OP_R0=pts.A1, k=5, c=0.1)
model.add_interaction("Spherical_1sFix", tag_I="Sph11", label="Spherical 11",
                      tag_S="S1", tag_F="A2", OP_R0=pts.A2)
model.add_interaction("Bushing_F_2s", tag_I="Bush21", label="Bushing 21",
                      tag_S=["S1", "S2"], tag_F=["P1", "P1"], k=150, c=12)
model.add_interaction("Bushing_M_2s", tag_I="Bush22", label="Bushing 22",
                      tag_S=["S1", "S2"], tag_F=["P1", "P1"], k=5, c=0.1)
model.add_interaction("Embedding_2s", tag_I="Sph21", label="Spherical 21",
                      tag_S=["S1", "S2"], tag_F=["P2", "P2"])

# Time integration
# ================
t0 = 0
tf = 5
dt = 1e-2
r = model.ivp_solve(t0, tf, dt)

# Plot
fig1, ax1 = r.figure_0_trajectory(fig_title='Trajectoire')
r.plot_trajectory(ax1, ["S1", "S2"], [["A1", "A2", "P1", "P2", "G"], ["P1", "P2", "G"]])
