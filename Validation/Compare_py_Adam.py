# -*- coding: utf-8 -*-
"""
Created on Wed Apr 10 16:57:47 2024

@author: debarbouillea
"""
import numpy as np
import os
import pickle
import matplotlib.pyplot as plt
import multicorps.multibody3D as mc
import importlib
importlib.reload(mc)

#file_path    = os.path.abspath("Result_sim_py.bin")
dir_path = "C:\\Users\\debarbouillea\\OneDrive - Supmeca\\Post-Doc\\02 - Code\\Multicorps\\Validation\\"
file_path = dir_path + "Result_sim_py.bin"
f = open(file_path, "rb")
Results_py = pickle.load(f)
Tags = pickle.load(f)
f.close()

ind = -1
for  x in Tags:
    ind += 1
    jnd = ind // 5
    knd = ind % 5

    name = Tags[x][2]
    file_path = dir_path + name
    f = open(file_path, 'r')
    f.readline()
    f.readline()
    titles = f.readline()[:-1].split("\t")
    titles = [x[1:-1] for x in titles]
    L = f.read()[:-3].split('\n')
    data_Adam = np.array([x.split("\t") for x in L], dtype=np.float32)
    data_py = Results_py[x]
    fig, ax = plt.subplots()
    if jnd == 1:
        index = titles.index('cm_Z2     ')
        ax.plot(data_py.q['S2'][2], 'r-')
    else:
        index = titles.index('cm_Z1     ')
        ax.plot(data_py.q['S1'][2], 'r-')
    ax.plot(data_Adam[:, index], 'b--')
