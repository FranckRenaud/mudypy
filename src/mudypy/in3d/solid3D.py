# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F.RENAUD and A.DEBARBOUILLE
"""

import numpy as np

from .utils3D import zer3, zer33, zer8, q_id, \
    rotation, quat_product, quat_conjugate
from .frame3D import Frame


class Graphic:
    def __init__(self):
        self.color = 'k'
        self.style = '-'
        self.m_size = 12
        self.t_size = 10

    def set_style(self, style='k', color='-', marker_size=12, text_size=10):
        self.color = color
        self.style = style
        self.m_size = marker_size
        self.t_size = text_size


# class Frame:
#     def __init__(self, label="frame", P=zer3, p=q_id):
#         self.label = label
#         self.position = P
#         self.p = p

#     def copy(self):
#         label   = self.label
#         P       = np.copy(self.position)
#         p   = self.p
#         f = Frame(label=label, P=P, p=p)
#         return f

#     def __repr__(self):
#         s  = "class {} in {}\n".format(
#             self.__class__.__name__, self.__class__.__module__)
#         # s += "at {}\n".format(hex(id(self)))
#         # s += ".label \t\t = {}\n".format(self.label)
#         s += ".position \t = [{:.2f}, {:.2f}, {:.2f}] m\n".format(*self.position)
#         s += ".p \t\t\t = [{:.2f}, {:.2f}, {:.2f}, {:.2f}]".format(*self.p)
#         return s


class Solid:
    # renomer iy? adaptation 3D
    def __init__(self, label="solid", m=1.0, iy=zer33, q_t0=zer8, dq_t0=np.copy(zer8)):

        self.label = label
        self.m = m
        self.iy = iy

        self.q_t0 = q_t0
        self.dq_t0 = dq_t0
        self.n_dof = 8  # 7 degrés de liberté + la condition de quaternion normé
        self.frames = {"G": Frame(label="G")}
        self.ind_q = []
        self.ind_dq = []

        self.graph = Graphic()

    # Modifié pour calculé les masses et inerties avec les bonnes dimensions
    def mass(self):
        m = self.m
        M = np.diag([m, m, m, 0.0, 0, 0, 0, 0])
        return M

    def weight(self, g):
        m = self.m
        F = np.array([0.0, 0, -m * g, 0, 0, 0, 0, 0])
        return F

    def frame_add(self, tag_F="frame", label="frame", P_t0=zer3, p=q_id):  # Valeur de P_t0 et q
        R = rotation(self.q_t0[3:7])
        P_Rs = R.T @ (P_t0 - self.q_t0[0:3])

        q_SL = quat_product(quat_conjugate(self.q_t0[3:7]), p)
        self.frames[tag_F] = Frame(label=label, P=P_Rs, p=q_SL)

    def copy(self):
        label   = self.label
        m       = self.m
        iy      = self.iy
        q_t0    = np.copy(self.q_t0)
        s = Solid(label=label, m=m, iy=iy, q_t0=q_t0)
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
        s += ".q_t0 \t = {}\n".format(self.q_t0)
        s += ".dq_t0 \t = {}\n".format(self.dq_t0)
        s += ".ind_q \t = {}\n".format(self.ind_q)
        s += ".ind_dq  = {}\n".format(self.ind_dq)
        s += ".frames{}".format( list(self.frames.keys()))
        return s

    def _properties(self):
        s = self.__repr__()
        for i, f in self.frames.items():
            s += "\n\n.frames['{}']\n\t".format( i)
            s += f.__repr__().replace("\n", "\n\t")
        return s

    def properties(self):
        print(self._properties())

    def methods(self):
        s  = "\n.mass_weight(g)\n"
        s += ".add_frame(tag_F, label, P_t0, Xs)\n"
        s += ".properties()\n"
        s += ".methods()\n"
        print(s)
