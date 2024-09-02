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
import tkinter as Tk
importlib.reload(mc)

#file_path    = os.path.abspath("Result_sim_py.bin")
dir_path = "C:\\Users\\debarbouillea\\OneDrive - Supmeca\\Post-Doc\\02 - Code\\Multicorps\\Validation\\"
file_path = dir_path + "Cas_test_py_Adams.bin"
f = open(file_path, "rb")
Results_py = pickle.load(f)
Tags = pickle.load(f)
f.close()

Dir = ['X', 'Y', 'Z']

for  x in Tags:

    name = Tags[x][2]
    file_path = dir_path + name
    try:
        f = open(file_path, 'r')
        f.readline()
        f.readline()
        titles = f.readline()[:-1].split("\t")
        titles = [x[1:-1] for x in titles]
        L = f.read()[:-3].split('\n')
        data_Adam = np.array([x.split("\t") for x in L], dtype=np.float32)
        data_py = Results_py[x]
        fig, Ax = plt.subplots()
        Ax.set_title(x, y=1, pad=24)
        Ax.axis('off')
        axs = fig.subplots(1, 3)
        for ind, direction in enumerate(Dir):
            index = titles.index('cm_' + direction + x[0] + '     ')
            axs[ind].plot(data_py.q['S' + x[0]][ind], 'r-')
            axs[ind].plot(data_Adam[:, index], 'b--')
            axs[ind].set_title(direction)
    except FileNotFoundError:
        print("File named " + name + " doesn't exist")
