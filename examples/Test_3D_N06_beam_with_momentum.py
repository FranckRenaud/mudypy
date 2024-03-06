# -*- coding: utf-8 -*-
"""
Created on Wed Feb  7 15:51:39 2024

@author: mathe
"""
# import sys
# import time

import numpy as np
import multicorps.multibody3D as mc
import importlib
importlib.reload(mc)


###########################################################################
# Model building example
###########################################################################

# Initialisation of the model
# ===========================
model = mc.Model()
model.print_adv = "on"
# Creation of a 1 meter length chain of solids
# ============================================
Nb_solid = 20  # Number of solids in the chain
L = 1 / Nb_solid  # Lenght of each chain element
m = 0.2 / Nb_solid  # mass of 200 g spread over the chain elements
iy = 1e-5 * np.eye(3)  # Solid inertia
q_id = np.array([1, 0, 0, 0])

# Initial direction of the chain
OP_R0 = np.array([0, 0, 0])
u = np.array([1, 0, 0])
u = u / np.linalg.norm(u)
v = np.array([0,  1, 0])
k = 10000
c = 10
k_mom = 10000
c_mom = 1

# List of solids
S_list = []
for ind in range(0, Nb_solid):
    # print(ind)
    # Solid's name
    tag_S = "S" + str(ind)
    label = "Solid " + str(ind)
    S_list.append(tag_S)
    # Center of gravity and points for hinges definition
    P0 = OP_R0 + ind*L * u
    G  = OP_R0 + (ind*L + L/2) * u
    P1 = OP_R0 + (ind+1)*L * u
    # Creation of the solid ind
    model.add_solid(tag_S=tag_S, label=label, m=m, iy=iy, G_t0=G, u=u, v=v)
    model.add_frame(tag_S=tag_S, tag_F="P0", label="P0", P_t0=P0, u=u, v=v)
    model.add_frame(tag_S=tag_S, tag_F="P1", label="P1", P_t0=P1, u=u, v=v)

# List of interactions
model.add_interaction("Bushing_F_1sFix", tag_I="bush_bati_F", label="Bushing entre S0 et le bati",
                      tag_S="S0", tag_F="P0", OP_R0=OP_R0, k=k, c=c)
model.add_interaction("Bushing_M_1sFix", tag_I="bush_bati_M", label="Bushing en moment entre S0 et le bati",
                      tag_S="S0", tag_F="P0", OP_R0=OP_R0, k=k_mom, c=c_mom)
for ind in range(0, Nb_solid-1):
    tag_S0 = "S" + str(ind)
    tag_S1 = "S" + str(ind + 1)
    tag_I = "bush_F_" + str(ind) + "_" + str(ind+1)
    label = "Bushing entre " + tag_S0 + " et " + tag_S1
    model.add_interaction("Bushing_F_2s", tag_I=tag_I, label=label,
                          tag_S=[tag_S0, tag_S1], tag_F=["P1", "P0"], OP_R0=OP_R0, k=k, c=c)
    tag_I = "bush_M_" + str(ind) + "_" + str(ind+1)
    label = "Bushing en moment entre " + tag_S0 + " et " + tag_S1
    model.add_interaction("Bushing_M_2s", tag_I=tag_I, label=label,
                          tag_S=[tag_S0, tag_S1], tag_F=["P1", "P0"], OP_R0=OP_R0, k=k_mom, c=c_mom)
# Time integration
# ================
t0 = 0
tf = 0.005
dt = 1e-3
r = model.ivp_solve(t0, tf, dt)

# Plot
fig2, ax2 = r.figure_0_trajectory(fig_title='Trajectoire_3Db')
r.plot_trajectory(ax2, S_list, [["P0", "P1"]]*Nb_solid, legend="off")
