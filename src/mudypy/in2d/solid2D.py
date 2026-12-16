# -*- coding: utf-8 -*-
"""
Created on Mon Dec 18 15:29:14 2023

@author: renaudf
"""

import numpy as np

from .utils2D import zer2, zer3, V_1_0, rotation, position
from ..solid import Solid as _Solid
from .frame2D import Frame


class Solid(_Solid):
    def __init__(self, label="solid", m=1.0, iy=0.01, q_t0=zer3, color=[0, 0, 1], marker='+'):
        self.label = label
        self.m = m
        self.iy = iy

        self.q_t0 = q_t0
        self.dq_t0 = np.copy(zer3)
        self.n_dof = 3
        self.frames = {"G": Frame(label="G")}
        self.ind_q = [-np.inf]
        self.ind_dq = [-np.inf]
        self.color = color
        self.marker = marker
        self._curv = []

    def mass(self):
        m = self.m
        iy = self.iy
        M = np.diag([m, m, iy])
        return M

    def weight(self, g):
        m = self.m
        iy = self.iy
        F = np.array([0, -m*g, 0])
        return F

    def add_frame(self, tag_F="frame", label="frame", P_t0=zer2, Xs=V_1_0):
        R = rotation(self.q_t0)
        P_Rs = R.T @ (P_t0 - self.q_t0[0:2])
        theta = np.arctan2(-Xs[1], Xs[0]) - self.q_t0[2]
        self.frames[tag_F] = Frame(label=label, P=P_Rs, theta=theta)
        return theta
    
    def draw_t0(self, ax):
        Nb = len(self.frames)
        G = self.q_t0[0:2]
        P = np.zeros((2, 2*Nb))
        ind = 0
        for item, value in self.frames.items():
            P[:, ind] = G
            P[:, ind+1] = position(self.q_t0, value.position)
            ind += 2
        self._curv, = ax.plot(P[0], P[1], label=self.label,
                             color=self.color, marker=self.marker,
                             fillstyle='none', markersize=8)
        
    def draw(self, ax, q):
        Nb = len(self.frames)
        G = q[0:2]
        P = np.zeros((2, 2*Nb))
        ind = 0
        for item, value in self.frames.items():
            P[:, ind] = G
            P[:, ind+1] = position(q, value.position)
            ind += 2
        self._curv.set_data(P[0], P[1])
        
    def copy(self):
        label   = self.label
        m       = self.m
        iy      = self.iy
        q_t0    = np.copy(self.q_t0)
        color = self.color
        marker = self.marker
        s = Solid(label=label, m=m, iy=iy, q_t0=q_t0, color=color, marker=marker)
        for k, v in self.frames.items():
            s.frames[k] = v.copy()
        return s

    def __repr__(self):
        s  = "class {} in {}\n".format(self.__class__.__name__, self.__class__.__module__)
        # s += "at {}\n".format(hex(id(self)))
        s += ".label \t = {}\n".format(self.label)
        s += ".m \t\t = {} kg\n".format(self.m)
        s += ".iy \t = {} kg.m^2\n".format(self.iy)
        s += ".n_dof \t = {}\n".format(self.n_dof)
        s += ".q_t0 \t = [{:.2f}, {:.2f}, {:.2f}]\n".format(*self.q_t0)
        s += ".dq_t0 \t = [{:.2f}, {:.2f}, {:.2f}]\n".format(*self.dq_t0)
        s += ".ind_q \t = {}\n".format(self.ind_q)
        s += ".ind_dq  = {}\n".format(self.ind_dq)
        # s += ".ind_q \t = [{:3d}, {:3d}, {:3d}]\n".format(*self.ind_q)
        # s += ".ind_dq  = [{:3d}, {:3d}, {:3d}]\n".format(*self.ind_dq)
        s += ".frames{}".format( list(self.frames.keys()) )
        return s
