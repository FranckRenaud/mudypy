# -*- coding: utf-8 -*-
"""
Created on Tue Jan 30 10:04:38 2024

@author: renaudf
"""
import numpy as np

from .__init__ import Interaction, I_theta_theta
# from .._interaction2D import Interaction, I_theta_theta
from .._utils2D import zer2, position, velocity, transformation_v, transformation_a, virtual_power, rotation_a, Id2


class SpringDashpot_1sFix(Interaction):
    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=zer2, k=1e3, c=1, L0=0.5):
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
        self.L0 = L0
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

        # Force of the spring and the dashpot on point A
        F_BonA = Force(q, dq, self.GP_Rs, self.OP_R0, self.k, self.c, self.L0)

        # Matrix assembly
        matrices.B[np.ix_(self.ind_q)] += virtual_power(Fext=F_BonA, Mext=0, q=q, GP_Rs=self.GP_Rs)
        # print(F_BonA)
        # print(virtual_power(Fext=F_BonA, Mext=0, q=q, GP_Rs=self.GP_Rs))
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, matrices):
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        q = y[self.ind_q]
        dq = y[self.ind_dq]

        K, C = Stiffness_Damping(q, dq, self.GP_Rs, self.OP_R0, self.k, self.c, self.L0)
        matrices.jac_q[np.ix_(self.ind_q, self.ind_q)] += K
        matrices.jac_dq[np.ix_(self.ind_q, self.ind_q)] += C
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = SpringDashpot_1sFix()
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


class SpringDashpot_2s(Interaction):
    def __init__(self, label="SpringDashpot_2s",
                 tag_S=["tag_Sa", "tag_Sb"],
                 tag_F=["tag_Fa", "tag_Fb"],
                 k=1e3, c=1, L0=0.5):
        super().__init__()
        # Common properties
        self.label  = label  # Label of the interaction
        self.n_c    = 0      # Number of contraints equations
        self.tag_S  = tag_S  # Tags of the solids in interaction
        self.tag_F  = tag_F  # Tags of the frames in interaction
        # Specific properties
        # Constitutive law
        self.k = k
        self.c = c
        self.L0 = L0
        # Parameters of Solid A
        self.ind_q_a = []
        self.ind_dq_a = []
        self.GP_a = []
        # Parameters of Solid B
        self.ind_q_b = []
        self.ind_dq_b = []
        self.GP_b = []
        print("\nATTENTION SpringDashpot_2sFix n'est pas terminée\nBugs à prévoir\n\n")

    def _build(self, solids, param, info):
        # Solid Sa
        s_a = solids[self.tag_S[0]]
        f_a = s_a.frames[self.tag_F[0]]
        self.ind_q_a = s_a.ind_q
        self.ind_dq_a = s_a.ind_dq
        self.GP_a = f_a.position
        # Solid Sb
        s_b = solids[self.tag_S[1]]
        f_b = s_b.frames[self.tag_F[1]]
        self.ind_q_b = s_b.ind_q
        self.ind_dq_b = s_b.ind_dq
        self.GP_b = f_b.position

    def fun(self, t, y, matrices):
        # Parameters of Solid A
        q_a = y[self.ind_q_a]
        dq_a = y[self.ind_dq_a]
        GP_a = self.GP_a
        # Parameters of Solid B
        q_b = y[self.ind_q_b]
        dq_b = y[self.ind_dq_b]
        GP_b = self.GP_b

        # Force of the spring and the dashpot on point A
        F_BonA = spring_damper_force(q_a, dq_a, GP_a,
                                     q_b, dq_b, GP_b,
                                     self.k, self.c, self.L0)

        # Matrix assembly
        ind_a = np.ix_(self.ind_q_a)
        matrices.B[ind_a] += virtual_power(Fext=F_BonA, Mext=0,
                                           q=q_a, GP_Rs=GP_a)
        ind_b = np.ix_(self.ind_q_b)
        matrices.B[ind_b] += virtual_power(Fext=-F_BonA, Mext=0,
                                           q=q_b, GP_Rs=GP_b)
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, matrices):
        print("\nATTENTION SpringDashpot_2sFix n'est pas terminée\nBugs à prévoir\n\n")

    def draw(self):
        pass

    def copy(self):
        print("\nATTENTION SpringDashpot_2sFix n'est pas terminée\nBugs à prévoir\n\n")

    def __repr__(self):
        s = super().__repr__()
        s += "\nATTENTION SpringDashpot_2sFix n'est pas terminée\nBugs à prévoir\n\n"
        return s


def Deflection(q, dq, GP_Rs, OP_R0):
    # Relative displacement
    AB = OP_R0 - position(q, GP_Rs)
    # Relative velocity
    d_AB = - velocity(q, dq, GP_Rs)
    return AB, d_AB


def Force_direction(AB, d_AB):
    # Direction of the force
    Long_AB = np.linalg.norm(AB)
    # Normal behaviour of non-null spring length
    if Long_AB != 0:
        u = AB / Long_AB
    # Strange behaviour where A and B are coincident
    else:
        d_Long_AB = np.linalg.norm(d_AB)
        # If the velocity is non-null
        if d_Long_AB != 0:
            u = np.array([d_AB[1], - d_AB[0]]) / d_Long_AB
        # Most improbable case
        else:
            u = np.random.rand(2)
            u = u / np.linalg.norm(u)
    return u


def Force(q, dq, GP_Rs, OP_R0, k, c, L0):
    # Deflection of the spring and dahspot
    AB, d_AB = Deflection(q, dq, GP_Rs, OP_R0)
    # Direction of the force
    u = Force_direction(AB, d_AB)
    # Deflection
    Long_AB = np.linalg.norm(AB)
    delta   = Long_AB - L0
    d_delta = u @ d_AB
    # Force of the spring and the dashpot on point A
    F_BonA = ( k * delta + c * d_delta ) * u
    return F_BonA


def Stiffness_Damping(q, dq, GP_Rs, OP_R0, k, c, L0):
    # Deflection of the spring and dahspot
    AB, d_AB = Deflection(q, dq, GP_Rs, OP_R0)
    # Direction of the force
    u = Force_direction(AB, d_AB)
    # Deflection
    Long_AB = np.linalg.norm(AB)
    delta   = Long_AB - L0
    d_delta = u @ d_AB
    # Force
    f = ( k * delta + c * d_delta )
    F_BonA = f * u

    # Transformation matrix
    Tv = transformation_v(q, GP_Rs)
    Ta = transformation_a(q, dq, GP_Rs)

    # Some definitions
    u_perp_Tv = (np.eye(2) - np.outer(u, u)) @ Tv
    TvT_u = Tv.T @ u
    uT_Ta = u @ Ta

    # Sub-matrix
    zeta = np.outer( TvT_u, TvT_u.T )
    nu = np.outer( TvT_u, uT_Ta )
    gamma = np.outer( TvT_u, d_AB / Long_AB ) @ u_perp_Tv
    mu = Tv.T @ u_perp_Tv / Long_AB

    K = - k * zeta - c * nu - c * gamma - f * mu + I_theta_theta * (F_BonA @ rotation_a(q) @ GP_Rs)
    C = - c * zeta
    return K, C


def spring_damper_force(q_a, dq_a, GP_a,
                        q_b, dq_b, GP_b,
                        k, c, L0):
    # Deflection of the spring and dahspot
    AB, d_AB = deflection(q_a, dq_a, GP_a, q_b, dq_b, GP_b)
    # Direction of the force
    u = load_direction(AB, d_AB)
    # deflection
    Long_AB = np.linalg.norm(AB)
    delta   = Long_AB - L0
    d_delta = u @ d_AB
    # Force of the spring and the dashpot on point A
    F_BonA = ( k * delta + c * d_delta ) * u
    return F_BonA


def deflection(q_a, dq_a, GP_a, q_b, dq_b, GP_b):
    # Relative displacement
    AB = position(q_b, GP_b) - position(q_a, GP_a)
    # Relative velocity
    d_AB = velocity(q_b, dq_b, GP_b) - velocity(q_a, dq_a, GP_a)
    return AB, d_AB


def load_direction(AB, d_AB):
    # Direction of the force
    Long_AB = np.linalg.norm(AB)
    # Normal behaviour of non-null spring length
    if Long_AB != 0:
        u = AB / Long_AB
    # Strange behaviour where A and B are coincident
    else:
        d_Long_AB = np.linalg.norm(d_AB)
        # If the velocity is non-null
        if d_Long_AB != 0:
            u = np.array([d_AB[1], - d_AB[0]]) / d_Long_AB
        # Most improbable case
        else:
            u = np.random.rand(2)
            u = u / np.linalg.norm(u)
    return u
