# -*- coding: utf-8 -*-
"""
Created on Tue Jan 30 10:04:05 2024

@author: renaudf
"""
import numpy as np

from .__init__ import Interaction, I_theta_theta
# from .._interaction2D import Interaction
from .._utils2D import zer2, position, velocity, transformation_v, transformation_a, virtual_power, rotation_a, Id2


class Bushing_1sFix(Interaction):
    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=zer2, k=1e4, c=1e2):
        super().__init__()
        # Number of contraints equations
        self.n_c = 0
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Position of hinge center in the galilean frame
        self.OP_R0 = OP_R0
        # Constitutive law
        self.k = k
        self.c = c
        # Parameters set by the ._build() method
        self.ind_c = []
        self.GP_Rs = []

    def _build(self, solids, param, info):
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.ind_q = s.ind_q
        self.ind_dq = s.ind_dq
        self.GP_Rs = f.position

    def fun(self, t, y, matrices):
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        q = y[self.ind_q]
        dq = y[self.ind_dq]
        # Relative displacement
        AB = self.OP_R0 - position(q, self.GP_Rs)
        # Relative velocity
        d_AB = - velocity(q, dq, self.GP_Rs)
        # Force in the galilean frame
        F = self.k * AB + self.c * d_AB
        # Matrix assembly
        matrices.B[np.ix_(self.ind_q)] += virtual_power(Fext=F, Mext=0, q=q, GP_Rs=self.GP_Rs)
        # print(F)
        # print(virtual_power(F, 0, q, self.GP_Rs))
        return matrices

    def fun_post(self):
        pass

    def jac(self):
        pass

    def draw(self):
        pass

    def copy(self):
        i = Bushing_1sFix()
        i._copy(self)
        i.tag_S  = self.tag_S
        i.tag_F  = self.tag_F
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)
        s += ".OP_R0 \t = {}\n".format(self.OP_R0)
        s += ".GP_Rs  = {}\n".format(self.GP_Rs)
        return s


class Bushing_2s(Interaction):
    def __init__(self, tag_S=["tag_S1", "tag_S2"], tag_F=["tag_F1", "tag_F2"], k=1e4, c=1e2):
        super().__init__()
        # Number of contraints equations
        self.n_c = 0
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Constitutive law
        self.k = k
        self.c = c
        # Parameters set by the ._build() method
        self.ind_c = []
        self.GP_Rs = []

    def _build(self, solids, param, info):
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.ind_q = s.ind_q
        self.ind_dq = s.ind_dq
        self.GP_Rs = f.position
        print("\nATTENTION Bushing_2s n'est pas terminée\nBugs à prévoir dans le _build\n\n")

    def fun(self, t, y, matrices):
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        q = y[self.ind_q]
        dq = y[self.ind_dq]
        # Relative displacement
        AB = self.OP_R0 - position(q, self.GP_Rs)
        # Relative velocity
        d_AB = - velocity(q, dq, self.GP_Rs)
        # Force in the galilean frame
        F = self.k * AB + self.c * d_AB
        # Matrix assembly
        matrices.B[np.ix_(self.ind_q)] += virtual_power(Fext=F, Mext=0, q=q, GP_Rs=self.GP_Rs)
        print(F)
        print(virtual_power(F, 0, q, self.GP_Rs))
        return matrices

    def fun_post(self):
        pass

    def jac(self):
        pass

    def draw(self):
        pass

    def copy(self):
        i = Bushing_1sFix()
        i._copy(self)
        i.tag_S  = self.tag_S
        i.tag_F  = self.tag_F
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)
        s += ".OP_R0 \t = {}\n".format(self.OP_R0)
        s += ".GP_Rs  = {}\n".format(self.GP_Rs)
        return s
