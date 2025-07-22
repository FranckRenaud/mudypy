# -*- coding: utf-8 -*-
"""
Created on Tue Jan 30 10:01:32 2024

@author: renaudf
"""
import numpy as np

from .__init__ import Interaction, I_theta_theta
# from .._interaction2D import Interaction
from .._utils2D import zer2, position, velocity, transformation_v, transformation_a, virtual_power, rotation_a, Id2


class HingeJoint_1sFix(Interaction):
    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=zer2):
        super().__init__()
        # Number of contraints equations
        self.n_c = 2
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Position of hinge center in the galilean frame
        self.OP_R0 = OP_R0
        # Parameters set by the ._build() method
        self.ind_c = []
        self.GP_Rs = []
        self.ind_q = np.ones(3) * np.nan
        self.ind_dq = np.ones(3) * np.nan
        self.bmgt_2xiw0 = 0
        self.bmgt_w02 = 0

    def _build(self, solids, param, info):
        # For the solid
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.ind_q = s.ind_q
        self.ind_dq = s.ind_dq
        self.GP_Rs = f.position
        # Baumgarte's parameters
        self.bmgt_2xiw0 = param.bmgt._2xiw0
        self.bmgt_w02 = param.bmgt._w02

    def fun(self, t, y, matrices):
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        q = y[self.ind_q]
        dq = y[self.ind_dq]
        # Acceleration terms
        Ca = - transformation_v(q, self.GP_Rs)
        Da = transformation_a(q, dq, self.GP_Rs) @ dq
        # Velocity term d_AB
        d_AB = - velocity(q, dq, self.GP_Rs)
        # Position term AB
        AB = self.OP_R0 - position(q, self.GP_Rs)
        # Matrix assembly
        matrices.C[np.ix_(self.ind_c, self.ind_q)] = Ca
        matrices.D[self.ind_c] = Da - self.bmgt_2xiw0 * d_AB - self.bmgt_w02 * AB

        return matrices

    def fun_post(self):
        pass

    def jac(self):
        pass

    def draw(self):
        pass

    def copy(self):
        i = HingeJoint_1sFix()
        i._copy(self)
        i.tag_S  = self.tag_S
        i.tag_F  = self.tag_F
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)
        s += ".OP_R0 \t = {}\n".format(self.OP_R0)
        s += ".GP_Rs  = {}\n".format(self.GP_Rs)
        s += ".bmgt_2xiw0 \t = {}\n".format(self.bmgt_2xiw0)
        s += ".bmgt_w02  = {}\n".format(self.bmgt_w02)
        return s


class HingeJoint_2s(Interaction):
    def __init__(self, tag_S=["tag_S0", "tag_S1"], tag_F=["tag_F0", "tag_F1"]):
        super().__init__()
        # Number of contraints equations
        self.n_c = 2
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Parameters set by the ._build() method
        self.ind_c = []
        self.GP_Rs0 = []
        self.GP_Rs1 = []
        self.ind_q0 = np.ones(3) * np.nan
        self.ind_q1 = np.ones(3) * np.nan
        self.ind_dq0 = np.ones(3) * np.nan
        self.ind_dq1 = np.ones(3) * np.nan
        self.bmgt_2xiw0 = 0
        self.bmgt_w02 = 0

    def _build(self, solids, param, info):
        # For solid 0
        s0 = solids[self.tag_S[0]]
        f0 = s0.frames[self.tag_F[0]]
        self.ind_q0 = s0.ind_q
        self.ind_dq0 = s0.ind_dq
        self.GP_Rs0 = f0.position
        # For solid 1
        s1 = solids[self.tag_S[1]]
        f1 = s1.frames[self.tag_F[1]]
        self.ind_q1 = s1.ind_q
        self.ind_dq1 = s1.ind_dq
        self.GP_Rs1 = f1.position
        # Baumgarte's parameters
        self.bmgt_2xiw0 = param.bmgt._2xiw0
        self.bmgt_w02 = param.bmgt._w02

    def fun(self, t, y, matrices):
        # Vector AB = 0
        # with A the point defined by tag_F0 in Solid tag_S0
        q0 = y[self.ind_q0]
        dq0 = y[self.ind_dq0]
        GP_Rs0 = self.GP_Rs0
        # with B the point defined by tag_F1 in Solid tag_S1
        q1 = y[self.ind_q1]
        dq1 = y[self.ind_dq1]
        GP_Rs1 = self.GP_Rs1
        # Acceleration terms
        C0 = - transformation_v(q0, GP_Rs0)
        C1 = + transformation_v(q1, GP_Rs1)
        D0 = transformation_a(q0, dq0, GP_Rs0) @ dq0
        D1 = transformation_a(q1, dq1, GP_Rs1) @ dq1
        D = D0 - D1
        # Velocity term d_AB
        d_AB = velocity(q1, dq1, GP_Rs1) - velocity(q0, dq0, GP_Rs0)
        # Position term AB
        AB = position(q1, GP_Rs1) - position(q0, GP_Rs0)
        # Matrix assembly
        matrices.C[np.ix_(self.ind_c, self.ind_q0)] = C0
        matrices.C[np.ix_(self.ind_c, self.ind_q1)] = C1
        matrices.D[self.ind_c] = D - self.bmgt_2xiw0 * d_AB - self.bmgt_w02 * AB

        return matrices

    def fun_post(self):
        pass

    def jac(self):
        pass

    def draw(self):
        pass

    def copy(self):
        i = HingeJoint_1sFix()
        i._copy(self)
        i.tag_S  = self.tag_S
        i.tag_F  = self.tag_F
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)
        s += ".OP_R0 \t = {}\n".format(self.OP_R0)
        s += ".GP_Rs  = {}\n".format(self.GP_Rs)
        s += ".bmgt_2xiw0 \t = {}\n".format(self.bmgt_2xiw0)
        s += ".bmgt_w02  = {}\n".format(self.bmgt_w02)
        return s
