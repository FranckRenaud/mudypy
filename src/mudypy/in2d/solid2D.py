# -*- coding: utf-8 -*-
"""
Created on Mon Dec 18 15:29:14 2023

@author: renaudf
"""

import numpy as np

from .utils2D import zer2, zer3, V_1_0, rotation, position
from ..solid import Solid as _Solid
from ..visualisation.visual_solid import VisualSolid
from .utils2D import zer2, zer3, V_1_0, rotation
from .frame2D import Frame


class Solid(_Solid):
    def __init__(self, label="solid", m=1.0, iy=0.01, q_t0=zer3):
        self.label = label
        self.m = m
        self.iy = iy

        self.q_t0 = q_t0
        self.dq_t0 = np.copy(zer3)
        self.n_dof = 3
        self.frames = {"G": Frame(label="G")}
        self.ind_q = [-np.inf]
        self.ind_dq = [-np.inf]

        # Visual representation
        self.visual = VisualSolid()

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

    def frame_add(self, tag_F="frame", label="frame", P_t0=zer2, Xs=V_1_0):
        R = rotation(self.q_t0)
        P_Rs = R.T @ (P_t0 - self.q_t0[0:2])
        theta = np.arctan2(-Xs[1], Xs[0]) - self.q_t0[2]
        self.frames[tag_F] = Frame(label=label, P=P_Rs, theta=theta)

    def visual_default(self):
        Nframe = len(self.frames)
        points = np.zeros((Nframe, 3))
        ind = 0
        for key, val in self.frames.items():
            points[ind, [0, 2]] = val.position
            ind += 1
        self.visual.star(points)

    def visual_update(self):
        pass

    def copy(self):
        label = self.label
        m = self.m
        iy = self.iy
        q_t0 = np.copy(self.q_t0)
        s = Solid(label=label, m=m, iy=iy, q_t0=q_t0)
        for k, v in self.frames.items():
            s.frames[k] = v.copy()
        return s

    def __repr__(self):
        s = "class {} in {}\n".format(
            self.__class__.__name__, self.__class__.__module__)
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
        s += ".frames{}".format(list(self.frames.keys()))
        return s
