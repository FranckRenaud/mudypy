# -*- coding: utf-8 -*-
"""
Created on Wed Nov 22 00:12:49 2023

@author: renaudf
"""
# import sys
# import time

import numpy as np
import multicorps.multibody2D as mc
# import importlib
# importlib.reload(mc)

###########################################################################
# Model building example
###########################################################################

# Initialisation of the model
# ===========================
model = mc.Model()

# Creation of a 1 meter length chain of solids
# ============================================
Nb_solid = 25  # Number of solids in the chain
L = 1 / Nb_solid  # Lenght of each chain element
m = 0.2 / Nb_solid  # mass of 200 g spread over the chain elements
iy = 1e-5  # Solid inertia

# Initial direction of the chain
OP_R0 = np.array([0, 0])
u = np.array([1, 0])
u = u / np.linalg.norm(u)

# List of solids
S_list = []
for ind in range(0, Nb_solid):
    print(ind)
    # Solid's name
    tag_S = "S" + str(ind)
    label = "Solid " + str(ind)
    S_list.append(tag_S)
    # Center of gravity and points for hinges definition
    P0 = OP_R0 + ind*L * u
    G  = OP_R0 + (ind*L + L/2) * u
    P1 = OP_R0 + (ind+1)*L * u
    Xs = P1 - P0
    # Creation of the solid ind
    model.add_solid(tag_S=tag_S, label=label, m=m, iy=iy, G_t0=G, Xs=Xs)
    model.add_frame(tag_S=tag_S, tag_F="P0", label="P0", P_t0=P0, Xs=Xs)
    model.add_frame(tag_S=tag_S, tag_F="P1", label="P1", P_t0=P1, Xs=Xs)

# List of interactions
model.add_interaction("HingeJoint_1sFix", tag_I="Piv_bati_0", label="Pivot entre S0 et le bati",
                      tag_S="S0", tag_F="P0", OP_R0=OP_R0)
for ind in range(0, Nb_solid-1):
    tag_S0 = "S" + str(ind)
    tag_S1 = "S" + str(ind + 1)
    tag_I = "Piv_" + str(ind) + "_" + str(ind+1)
    label = "Pivot entre " + tag_S0 + " et " + tag_S1
    model.add_interaction("HingeJoint_2s", tag_I=tag_I, label=label,
                          tag_S=[tag_S0, tag_S1], tag_F=["P1", "P0"])

# Time integration
# ================
t0 = 0
tf = 1
dt = 1e-2
r = model.ivp_solve(t0, tf, dt)

# Plot
fig1, ax1 = r.figure_0_trajectory(fig_title='Trajectoire')
r.plot_trajectory(ax1, S_list, [["P0", "P1"]]*Nb_solid, legend="on")
