# -*- coding: utf-8 -*-
"""
Created on Mon Nov 27 17:27:44 2023

@author: renaudf
"""

import numpy as np
# from multicorps.multibody2D import multibody2D as mc
import mudypy.in2d as mc
import importlib
importlib.reload(mc)

###############################################################################
# Vérification que la copie d'un Frame est indépendante
###############################################################################

f1 = mc.Frame()
f2 = f1
f3 = f1.copy()

print(f1)
print(f2)
print(f3)

f2.label = f2.label.replace("me", "nck is the best")
f2.position[0] = 1
f2.theta = 5
print("\n")
print(f1)
print(f2)
print(f3)

print("\n")
print( hex(id(f1.label)) == hex(id(f3.label)) )
print( hex(id(f1.position)) == hex(id(f3.position)) )
print( hex(id(f1.theta)) == hex(id(f3.theta)) )

###############################################################################
# Vérification que la copie d'un Solid est indépendante
###############################################################################

s1 = mc.Solid()
s1.frame_add(tag_F="P", label="P", P_t0=np.ones(2), Xs=np.array([0, 10]))
s2 = s1
s3 = s1.copy()

print("\n\n")
print(s1)
print(s2)
print(s3)

s1.label = "S1"
s1.m = 2
s1.iy = 1
s1.q_t0[0] = 1
s1.dq_t0[0] = 1
s1.iy = 1
print("\n")
print(s1)
print(s2)
print(s3)

print("\n")
print( hex(id(s1.label)) == hex(id(s3.label)) )
print( hex(id(s1.m)) == hex(id(s3.m)) )
print( hex(id(s1.iy)) == hex(id(s3.iy)) )
print( hex(id(s1.q_t0)) == hex(id(s3.q_t0)) )
print( hex(id(s1.dq_t0)) == hex(id(s3.dq_t0)) )

###############################################################################
# Vérification que la copie d'un Solid est indépendante
###############################################################################

i1 = mc.HingeJoint_1sFix()
i2 = i1
i3 = i1.copy()

print("\n\n")
print(i1)
print(i2)
print(i3)

i1.label = "label"
i1.n_c = 3
i1.n_sv = 12
i1.tag_S = ["S1", "S2", "S3"]
i1.tag_F = [["G", "P"], ["G", "P", "Q"], ["U"]]

print("\n")
print(i1)
print(i2)
print(i3)
