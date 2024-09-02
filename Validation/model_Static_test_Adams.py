# -*- coding: utf-8 -*-
"""
Created on Wed Mar 15 10:44:00 2024

@author: debarbouillea
"""

import numpy as np
import matplotlib.pyplot as plt
import os
import time
import pickle
import matplotlib.pyplot as plt
from multicorps.multibody3D._utils3D import rotation_inv
import multicorps.multibody3D as mc
import importlib
importlib.reload(mc)
pi = np.pi

###########################################################################
dir_path = "C:\\Users\\debarbouillea\\OneDrive - Supmeca\\Post-Doc\\02 - Code\\Multicorps\\Validation\\"
tag = "Mesure_2S_Bush.tab"
file_path = dir_path + tag
f = open(file_path, 'r')
f.readline()
f.readline()
titles = f.readline()[:-1].split("\t")
titles = [x[1:-1] for x in titles]
L = f.read()[:-3].split('\n')
data_Adam = np.array([x.split("\t") for x in L], dtype=np.float32)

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

def Make_test(Res_d, Res_s, x, t0, tf, dt, N):
    y = model.ivp_solve(t0, tf, dt)
    Res_d[x] = y.q['S1'][:7, -1]
    print(y.q['S1'][:,0])
    Init = dict()
    for ind,tag in enumerate(model.solids):
        Init[tag] = model.solids[tag].q_t0[0:7].copy()
        #model.solids[tag].q_t0[0:7] = Res_s[x][8*ind:7+8*ind].copy()
        model.solids[tag].q_t0[0:7] = y.q[tag][:7,-1].copy()
    Res_s[x] = model.ivp_solve(t0, tf, dt, method='Static', max_step=N, rtol=1e-6)
    for ind,tag in enumerate(model.solids):
        model.solids[tag].q_t0[0:7] = Init[tag].copy()
    # Trajectoire : PROVISOIR
    fig1, ax1 = y.figure_0_trajectory(fig_title='Trajectoire : ' + x)
    y.plot_trajectory(ax1, ["S2"], [['G', 'P1', 'P2']])

    fig, ax = plt.subplots()
    ax.plot(y.q['S1'][:3, :].T - Res_s[x][:3],'r-')
    ax.plot(y.q['S1'][3:7, :].T - Res_s[x][3:7],'b-')
    return Res_d, Res_s

###########################################################################
# Model building
###########################################################################
# Definition of points in the galilean frame


pts = mc.Struct()
pts.Ori = np.array([  0.0,    0.0,     0.0   ])
pts.G1  = np.array([ -0.03, 0.01,  0.05])
pts.G2  = np.array([  0.0,   -0.1,   0.2 ])

pts.A1  = np.array([0.15,  -0.25,   0.14 ])
pts.A2  = np.array([0.202, -0.095,  0.158])
pts.A2_Eq = pts.A2.copy() - [0, 0.1, 0.1]

pts.P1  = np.array([  0.1,   0.2,  0.5])
pts.P2  = np.array([ -0.12, -0.08, 0.1])
pts.P2_Eq = pts.P2 - [0.1, 0, 0.1]


# Definition of initial speed in the galilean frame
V_t0 = np.array([0.01, 0.01, 0.01])
# Definition of initial attitude in the galilean frame
Rot_1 = rot_z(30.0)
Rot_2 = rot_x(25.0)
Rot_3 = rot_z(55.0)
Rot1 = Rot_1 @ Rot_2 @ Rot_3

Rot_1 = rot_z(10.0)
Rot_2 = rot_x(28.0)
Rot_3 = rot_z(-19.0)
Rot2 = Rot_1 @ Rot_2 @ Rot_3

Rot_1 = rot_z(10.0)
Rot_2 = rot_x(20.0)
Rot_3 = rot_z(12.0)
Rot_loc010 = Rot_1 @ Rot_2 @ Rot_3

Rot_1 = rot_z(23.0)
Rot_2 = rot_x(-14.0)
Rot_3 = rot_z(71.0)
Rot_loc011 = Rot_1 @ Rot_2 @ Rot_3

Rot_1 = rot_z(-10.0)
Rot_2 = rot_x(45.0)
Rot_3 = rot_z(-31.0)
Rot_loc120 = Rot_1 @ Rot_2 @ Rot_3

Rot_1 = rot_z(-41.0)
Rot_2 = rot_x(33.0)
Rot_3 = rot_z(-16.0)
Rot_loc121 = Rot_1 @ Rot_2 @ Rot_3
# Initialisation of the model
# ===========================
model = mc.Model()
model.param.g = 9.81
model.param.bmgt_w0 = 50.0 * 2.0*3.141592

# Creation of solid 1
# ===================
model.add_solid(tag_S="S1", label="Solid 1", m=1.0, iy=0.1 / 6.0 * np.eye(3),
                G_t0=pts.G1, u=Rot1[0, :].copy(), v=Rot1[1, :].copy(), dq_t0=V_t0.copy())
# New frames added to solid 1

model.add_frame(tag_S="S1", tag_F="A1", label="A1", P_t0=pts.A1.copy(), u=Rot_loc010[0, :].copy(), v=Rot_loc010[1, :].copy())
model.add_frame(tag_S="S1", tag_F="A2", label="A2", P_t0=pts.A2.copy(), u=Rot_loc011[0, :].copy(), v=Rot_loc011[1, :].copy())
model.add_frame(tag_S="S1", tag_F="P1", label="P1", P_t0=pts.P1.copy(), u=Rot_loc120[0, :].copy(), v=Rot_loc120[1, :].copy())
model.add_frame(tag_S="S1", tag_F="P2", label="P2", P_t0=pts.P2.copy(), u=Rot_loc121[0, :].copy(), v=Rot_loc121[1, :].copy())

# Time integration
# ================
t0 = 0
tf = 20
dt = 1e-2
N = 1000

list_Inter = {"BushNL": "BushNL", "Bush": "Bush", "Sph": "Spherical", "Emb": "Embedding", "Piv": "Pivot", "Eqd": "Equidistance"}
ddl_locked = {"BushNL": 0, "Bush": 0, "Sph": 3, "Emb": 6, "Piv": 5, "Eqd": 1}
Names_file   = [ [ "Mesure_" + str(jnd + 1) + "S_" + list_Inter[x] + ".tab" for x in list_Inter] for jnd in range(2)]
Names_test   = [ [ str(jnd + 1) + " Solide - Full Bushing" for x in list_Inter] for jnd in range(2)]

Results_dyn = dict()
Results_sta = dict()
Tags    = dict()
for jnd in range(2):
    x = list(list_Inter.keys())
    for ind, tag in enumerate(x):
        Names_test[jnd][ind] += " : " + list_Inter[tag]
        Tags[Names_test[jnd][ind]] = [tag, ddl_locked[tag], Names_file[jnd][ind]]

Names_test = Names_test[0] + Names_test[1]

###############################################################################
#------------------------1 Solides -------------------------------------------#
###############################################################################

# Test 1: 1 Solide - Full Bushing Non-Lin
raidNL_F = {'x_dep':[-1,1],'x_F':[-100,100],'y_dep':[-1,1],'y_F':[-100,100],'z_dep':[-1,1],'z_F':[-100,100]}
amorNL_F = {'x_dep':[-1,1],'x_F':[-10,10],'y_dep':[-1,1],'y_F':[-10,10],'z_dep':[-1,1],'z_F':[-10,10]}
raidNL_M = {'x_dep':[-1,1],'x_F':[-5,5],'y_dep':[-1,1],'y_F':[-5,5],'z_dep':[-1,1],'z_F':[-5,5]}
amorNL_M = {'x_dep':[-1,1],'x_F':[-0.5,0.5],'y_dep':[-1,1],'y_F':[-0.5,0.5],'z_dep':[-1,1],'z_F':[-0.5,0.5]}
model.add_interaction("BushingNL_F_1sFix", tag_I="Bush11", label="Bushing 11", tag_S="S1", tag_F="A1", OP_R0=pts.A1.copy(), k=raidNL_F, c=amorNL_F)
model.add_interaction("BushingNL_M_1sFix", tag_I="Bush12", label="Bushing 12", tag_S="S1", tag_F="A1", k=raidNL_M, c=amorNL_M)
##Results_dyn, Results_sta = Make_test(Results_dyn, Results_sta, Names_test[0], t0, tf, dt, N)

# Test 2: 1 Solide - Full Bushing Lin
del model.interactions['Bush11'], model.interactions['Bush12']
model.add_interaction("Bushing_F_1sFix", tag_I="Bush11", label="Bushing 11", tag_S="S1", tag_F="A1", OP_R0=pts.A1.copy(), k=100.0, c=10.0)
model.add_interaction("Bushing_M_1sFix", tag_I="Bush12", label="Bushing 12", tag_S="S1", tag_F="A1", k=5.0, c=0.5)
##Results_dyn, Results_sta = Make_test(Results_dyn, Results_sta, Names_test[1], t0, tf, dt, N)

# Test 3: 1 Solide - Full Bushing + Spherical
model.interactions['Bush11'].k, model.interactions['Bush12'].k = 0, 0
model.add_interaction("Spherical_1sFix", tag_I="Sph11", label="Spherical 11", tag_S="S1", tag_F="A2", OP_R0=pts.A2.copy())
##Results_dyn, Results_sta = Make_test(Results_dyn, Results_sta, Names_test[2], t0, tf, dt, N)

# Test 4: 1 Solide - Full Bushing + Embedding
del model.interactions['Sph11']
model.add_interaction("Embedding_1sFix", tag_I="Emb11", label="Embedding 11", tag_S="S1", tag_F="A2", OP_R0=pts.A2.copy(), R_R0L=Rot_loc011.copy())
##Results_dyn, Results_sta = Make_test(Results_dyn, Results_sta, Names_test[3], t0, tf, dt, N)

# Test 5: 1 Solide - Full Bushing + Pivot
del model.interactions['Emb11']
model.add_interaction("Pivot_1sFix", tag_I="Piv11", label="Pivot 11", tag_S="S1", tag_F="A2", OP_R0=pts.A2.copy(), R_R0L=Rot_loc011.copy())
##Results_dyn, Results_sta = Make_test(Results_dyn, Results_sta, Names_test[4], t0, tf, dt, N)


# Test 6: 1 Solide - Full Bushing + Equidistance
del model.interactions['Piv11']
del model.solids['S1'].frames['A2']
model.add_frame(tag_S="S1", tag_F="A2", label="A2", P_t0=pts.A2_Eq, u=Rot_loc011[0, :].copy(), v=Rot_loc011[1, :].copy())
model.add_interaction("Equidistance_1sFix", tag_I="Eqd11", label="Equidistance 11", tag_S="S1", tag_F="A2", OP_R0=pts.A2.copy(), dist=np.linalg.norm(pts.A2 - pts.A2_Eq))
##Results_dyn, Results_sta = Make_test(Results_dyn, Results_sta, Names_test[5], t0, tf, dt, N)

###############################################################################
#------------------------2 Solides -------------------------------------------#
###############################################################################

# Test 7: 2 Solide - Full Bushing - Full Bushing Non-Lin
raidNL_F = {'x_dep':[-1,1],'x_F':[-200,200],'y_dep':[-1,1],'y_F':[-200,200],'z_dep':[-1,1],'z_F':[-200,200]}
amorNL_F = {'x_dep':[-1,1],'x_F':[-10,10],'y_dep':[-1,1],'y_F':[-10,10],'z_dep':[-1,1],'z_F':[-10,10]}
raidNL_M = {'x_dep':[-1,1],'x_F':[-10,10],'y_dep':[-1,1],'y_F':[-10,10],'z_dep':[-1,1],'z_F':[-10,10]}
amorNL_M = {'x_dep':[-1,1],'x_F':[-0.5,0.5],'y_dep':[-1,1],'y_F':[-0.5,0.5],'z_dep':[-1,1],'z_F':[-0.5,0.5]}
model.interactions['Bush11'].k, model.interactions['Bush12'].k = 100, 10
model.add_solid(tag_S="S2", label="Solid 2", m=1.2, iy=0.02 * np.eye(3),
                G_t0=pts.G2, u=Rot2[0, :].copy(), v=Rot2[1, :].copy(), dq_t0=V_t0.copy())
model.add_frame(tag_S="S2", tag_F="P1", label="P1", P_t0=pts.P1.copy(), u=Rot_loc120[0, :].copy(), v=Rot_loc120[1, :].copy())
model.add_frame(tag_S="S2", tag_F="P2", label="P2", P_t0=pts.P2.copy(), u=Rot_loc121[0, :].copy(), v=Rot_loc121[1, :].copy())

del model.interactions['Eqd11']
del model.solids['S1'].frames['A2']
model.add_frame(tag_S="S1", tag_F="A2", label="A2", P_t0=pts.A2.copy(), u=Rot_loc011[0, :].copy(), v=Rot_loc011[1, :].copy())
model.add_interaction("BushingNL_F_2s", tag_I="Bush21", label="Bushing 21", tag_S=["S1", "S2"], tag_F=["P1", "P1"], k=raidNL_F, c=amorNL_F)
model.add_interaction("BushingNL_M_2s", tag_I="Bush22", label="Bushing 22", tag_S=["S1", "S2"], tag_F=["P1", "P1"], k=raidNL_M, c=amorNL_M)
#Results_dyn, Results_sta = Make_test(Results_dyn, Results_sta, Names_test[6], t0, tf, dt, N)

# Test 8: 2 Solide - Full Bushing - Full Bushing Lin
del model.interactions['Bush21'], model.interactions['Bush22']
model.add_frame(tag_S="S1", tag_F="A2", label="A2", P_t0=pts.A2.copy(), u=Rot_loc011[0, :].copy(), v=Rot_loc011[1, :].copy())
model.add_interaction("Bushing_F_2s", tag_I="Bush21", label="Bushing 21", tag_S=["S1", "S2"], tag_F=["P1", "P1"], k=200.0, c=10.0)
model.add_interaction("Bushing_M_2s", tag_I="Bush22", label="Bushing 22", tag_S=["S1", "S2"], tag_F=["P1", "P1"], k=10.0, c=0.5)
#Results_dyn, Results_sta = Make_test(Results_dyn, Results_sta, Names_test[7], t0, tf, dt, N)

# Test 9: 2 Solide - Full Bushing - Full Bushing + Spherical
model.interactions['Bush21'].k, model.interactions['Bush22'].k = 0, 0
model.add_interaction("Spherical_2s", tag_I="Sph21", label="Spherical 21", tag_S=["S1", "S2"], tag_F=["P2", "P2"])
##Results_dyn, Results_sta = Make_test(Results_dyn, Results_sta, Names_test[8], t0, tf, dt, N)

# Test 10: 2 Solide - Full Bushing - Full Bushing + Embedding
del model.interactions['Sph21']
model.add_interaction("Embedding_2s", tag_I="Emb21", label="Embedding 21", tag_S=["S1", "S2"], tag_F=["P2", "P2"])
##Results_dyn, Results_sta = Make_test(Results_dyn, Results_sta, Names_test[9], t0, tf, dt, N)

# Test 11: 2 Solide - Full Bushing - Full Bushing + Pivot
del model.interactions['Emb21']
model.add_interaction("Pivot_2s", tag_I="Piv21", label="Pivot 21", tag_S=["S1", "S2"], tag_F=["P2", "P2"])
##Results_dyn, Results_sta = Make_test(Results_dyn, Results_sta, Names_test[10], t0, tf, dt, N)

# Test 12: 2 Solide - Full Bushing - Full Bushing + Equidistance
del model.interactions['Piv21']
del model.solids['S1'].frames['P2']
model.add_frame(tag_S="S1", tag_F="P2", label="P2", P_t0=pts.P2_Eq, u=Rot_loc121[0, :].copy(), v=Rot_loc121[1, :].copy())
model.add_interaction("Equidistance_2s", tag_I="Eqd21", label="Equidistance 21", tag_S=["S1", "S2"], tag_F=["P2", "P2"], dist=np.linalg.norm(pts.P2 - pts.P2_Eq))
##Results_dyn, Results_sta = Make_test(Results_dyn, Results_sta, Names_test[11], t0, tf, dt, N)

f_path    = os.path.abspath("model_complet_test_Adams")
dir_path  = os.path.dirname(f_path)
file_path = os.path.join(dir_path, "Cas_Test_Static.bin")
f = open(file_path, "wb")
pickle.dump(Results_dyn, f)
pickle.dump(Results_sta, f)
pickle.dump(Tags, f)
f.close()
