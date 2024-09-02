# -*- coding: utf-8 -*-
"""
Created on Wed Feb  7 15:07:46 2024

@author: mathe
"""

import numpy as np
from .._utils3D import velocity, position, virtual_power, quat_product, zer4, \
    I_3, I_4, zer3, zer34, zer37, MatConj, d_rotation, quat_tilde, rotation_inv,\
    quat_conjugate, E_quat_plus, rotation, quat_minus, quat_plus, E_quat_minus,\
    transformation_v_3D, transformation_a_3D, jac_transformation_f_3D, jac_transformation_a_3D
from .._interaction3D import Interaction

class Bushing_F_2s(Interaction):
    def __init__(self, tag_S=["tag_S1", "tag_S2"], tag_F=["tag_F1", "tag_F2"],
                 k=1, c=1):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Parameters set by the ._build() method
        self.GP_Rs1  = []

        self.ind_q2  = []
        self.ind_dq2 = []
        self.GP_Rs2  = []

        self.k = k
        self.c = c

    def _build(self, solids, param):
        # Solid 1
        s1 = solids[self.tag_S[0]]
        f1 = s1.frames[self.tag_F[0]]
        self.ind_q1 = s1.ind_q
        self.ind_dq1 = s1.ind_dq
        self.GP_Rs1 = f1.position
        # Solid 2
        s2 = solids[self.tag_S[1]]
        f2 = s2.frames[self.tag_F[1]]
        self.ind_q2 = s2.ind_q
        self.ind_dq2 = s2.ind_dq
        self.GP_Rs2 = f2.position

    def fun(self, t, y, matrices):
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Solid 1
        q1  = y[ind_q1]
        p1  = q1[3:]
        dq1 = y[ind_dq1]
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Position and Velocity term d_AB
        GB     = position(q2, GP_Rs2)
        d_GaB  = velocity(q2, dq2, GP_Rs2) - dq1[:3]
        Omg_01 = 2 * E_quat_plus(p1) @ dq1[3:]
        AB     = GB - position(q1, GP_Rs1)
        d_AB   = -np.cross(Omg_01, GB - q1[:3]) + d_GaB
        # Bushing force
        F_bushing = self.k * AB + self.c * d_AB
        # Virtual power
        P1 = virtual_power( F_bushing, zer3, q1, GP_Rs1)
        P2 = virtual_power(-F_bushing, zer3, q2, GP_Rs2)
        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.B[ind_q2] += P2
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, matrices):
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Solid 1
        q1  = y[ind_q1]
        p1  = q1[3:]
        dq1 = y[ind_dq1]
        dp1 = dq1[3:]
        R10 = rotation(p1)
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Position and Velocity term d_AB
        GB   = position(q2, GP_Rs2)
        d_GaB = velocity(q2, dq2, GP_Rs2) - dq1[:3]

        GaB_comp     = zer4.copy()
        GaB_comp[1:] = GB - q1[:3]
        GaB_t        = quat_tilde(GaB_comp)
        Omg_01       = zer4.copy()
        Omg_01[1:]   = 2 * E_quat_plus(p1) @ dp1
        Omg_01_t     = quat_tilde(Omg_01)

        AB   =  GB - position(q1, GP_Rs1)
        d_AB = - Omg_01_t @ (GB - q1[:3]) + d_GaB

        d_AB_q1          = -transformation_v_3D(q1,  GP_Rs1)
        d_AB_q2          =  transformation_v_3D(q2,  GP_Rs2)
        d_dAB_q1         =  np.zeros((3,7))
        d_dAB_q1[:, :3]  =  Omg_01_t
        d_dAB_q1[:, 3:]  = -2 * GaB_t @ E_quat_plus(dp1)
        d_dAB_q2         = -Omg_01_t @ transformation_v_3D(q2,  GP_Rs2) + jac_transformation_a_3D(dq2, GP_Rs2)
        d_dAB_dq1        =  np.zeros((3,7))
        d_dAB_dq1[:, :3] = -I_3
        d_dAB_dq1[:, 3:] =  2 * GaB_t @ E_quat_plus(p1)
        d_dAB_dq2        =  transformation_v_3D(q2,  GP_Rs2)
        # Bushing force
        F_bushing = self.k * AB + self.c * d_AB

        d_F_q1  = self.k * d_AB_q1 + self.c * d_dAB_q1
        d_F_q2  = self.k * d_AB_q2 + self.c * d_dAB_q2
        d_F_dq1 = self.c * d_dAB_dq1
        d_F_dq2 = self.c * d_dAB_dq2
        # Jacobian virtual power
        P1_q1  = virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + jac_transformation_f_3D( F_bushing, zer3, GP_Rs1)
        P1_q2  = virtual_power( d_F_q2, zer37, q1, GP_Rs1)
        P2_q1  = virtual_power(-d_F_q1, zer37, q2, GP_Rs2)
        P2_q2  = virtual_power(-d_F_q2, zer37, q2, GP_Rs2) \
            + jac_transformation_f_3D(-F_bushing, zer3, GP_Rs2)

        P1_dq1 = virtual_power( d_F_dq1, zer37, q1, GP_Rs1)
        P1_dq2 = virtual_power( d_F_dq2, zer37, q1, GP_Rs1)
        P2_dq1 = virtual_power(-d_F_dq1, zer37, q2, GP_Rs2)
        P2_dq2 = virtual_power(-d_F_dq2, zer37, q2, GP_Rs2)
        # Matrix assembly
        matrices.F[np.ix_(ind_q1, ind_q1)]  += P1_q1
        matrices.F[np.ix_(ind_q1, ind_q2)]  += P1_q2
        matrices.F[np.ix_(ind_q2, ind_q1)]  += P2_q1
        matrices.F[np.ix_(ind_q2, ind_q2)]  += P2_q2

        matrices.F[np.ix_(ind_q1, ind_dq1)] += P1_dq1
        matrices.F[np.ix_(ind_q1, ind_dq2)] += P1_dq2
        matrices.F[np.ix_(ind_q2, ind_dq1)] += P2_dq1
        matrices.F[np.ix_(ind_q2, ind_dq2)] += P2_dq2
        return matrices

    def Static(self, y, lamb, matrices):
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        # Solid
        q1  = y[ind_q1]
        q2  = y[ind_q2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        d_AB_q1  = -transformation_v_3D(q1,  GP_Rs1)
        d_AB_q2  =  transformation_v_3D(q2,  GP_Rs2)

        # Position term d_AB
        AB   = position(q2, GP_Rs2) - position(q1, GP_Rs1)
        # Bushing force
        F_bushing = self.k * AB
        d_F_q1  = self.k * d_AB_q1
        d_F_q2  = self.k * d_AB_q2
        # Virtual power
        P1 = virtual_power( F_bushing, zer3, q1, GP_Rs1)
        P2 = virtual_power(-F_bushing, zer3, q2, GP_Rs2)

        P1_q1  = virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + jac_transformation_f_3D( F_bushing, zer3, GP_Rs1)
        P1_q2  = virtual_power( d_F_q2, zer37, q1, GP_Rs1)
        P2_q1  = virtual_power(-d_F_q1, zer37, q2, GP_Rs2)
        P2_q2  = virtual_power(-d_F_q2, zer37, q2, GP_Rs2) \
            + jac_transformation_f_3D(-F_bushing, zer3, GP_Rs2)

        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.B[ind_q2] += P2
        matrices.A[np.ix_(ind_q1, ind_q1)]  += P1_q1
        matrices.A[np.ix_(ind_q1, ind_q2)]  += P1_q2
        matrices.A[np.ix_(ind_q2, ind_q1)]  += P2_q1
        matrices.A[np.ix_(ind_q2, ind_q2)]  += P2_q2
        return matrices

    def Newmark(self, t, y, lamb, matrices):
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Solid 1
        q1  = y[ind_q1]
        dq1 = y[ind_dq1]
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Position and Velocity term d_AB
        AB   = position(q2, GP_Rs2)      - position(q1, GP_Rs1)
        d_AB = velocity(q2, dq2, GP_Rs2) - velocity(q1, dq1, GP_Rs1)

        d_AB_q1  = -transformation_v_3D(q1,  GP_Rs1)
        d_AB_q2  =  transformation_v_3D(q2,  GP_Rs2)
        d_dAB_q1 = -transformation_v_3D(dq1, GP_Rs1)
        d_dAB_q2 =  transformation_v_3D(dq2, GP_Rs2)
        d_dAB_q1[:, :3] = 0
        d_dAB_q2[:, :3] = 0
        # Bushing force
        F_bushing = self.k * AB + self.c * d_AB

        d_F_q1  = self.k * d_AB_q1 + self.c * d_dAB_q1
        d_F_q2  = self.k * d_AB_q2 + self.c * d_dAB_q2
        d_F_dq1 = self.c * d_AB_q1
        d_F_dq2 = self.c * d_AB_q2
        # Virtual power
        P1 = virtual_power( F_bushing, zer3, q1, GP_Rs1)
        P2 = virtual_power(-F_bushing, zer3, q2, GP_Rs2)
        # Jacobian virtual power
        P1_q1  = virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + jac_transformation_f_3D( F_bushing, zer3, GP_Rs1)
        P1_q2  = virtual_power( d_F_q2, zer37, q1, GP_Rs1)
        P2_q1  = virtual_power(-d_F_q1, zer37, q2, GP_Rs2)
        P2_q2  = virtual_power(-d_F_q2, zer37, q2, GP_Rs2) \
            + jac_transformation_f_3D(-F_bushing, zer3, GP_Rs2)

        P1_dq1 = virtual_power( d_F_dq1, zer37, q1, GP_Rs1)
        P1_dq2 = virtual_power( d_F_dq2, zer37, q1, GP_Rs1)
        P2_dq1 = virtual_power(-d_F_dq1, zer37, q2, GP_Rs2)
        P2_dq2 = virtual_power(-d_F_dq2, zer37, q2, GP_Rs2)
        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.B[ind_q2] += P2

        matrices.F[np.ix_(ind_q1, ind_q1)]  += P1_q1
        matrices.F[np.ix_(ind_q1, ind_q2)]  += P1_q2
        matrices.F[np.ix_(ind_q2, ind_q1)]  += P2_q1
        matrices.F[np.ix_(ind_q2, ind_q2)]  += P2_q2

        matrices.F[np.ix_(ind_q1, ind_dq1)] += P1_dq1
        matrices.F[np.ix_(ind_q1, ind_dq2)] += P1_dq2
        matrices.F[np.ix_(ind_q2, ind_dq1)] += P2_dq1
        matrices.F[np.ix_(ind_q2, ind_dq2)] += P2_dq2
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = Bushing_F_2s()
        i._copy(self)
        i.ind_c   = self.ind_c

        i.GP_Rs1  = self.GP_Rs1

        i.ind_q2  = self.ind_q2
        i.ind_dq2 = self.ind_dq2
        i.GP_Rs2  = self.GP_Rs2

        i.k       = self.k
        i.c       = self.c

        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)

        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)

        s += ".ind_q2 \t = {}\n".format(self.ind_q2)
        s += ".ind_dq2  = {}\n".format(self.ind_dq2)
        s += ".GP_Rs2  = {}\n".format(self.GP_Rs2)

        s += ".k  = {}\n".format(self.k)
        s += ".c  = {}\n".format(self.c)
        return s


class Bushing_M_2s(Interaction):
    def __init__(self, tag_S=["tag_S1", "tag_S2"], tag_F=["tag_F1", "tag_F2"],
                 k=1, c=1):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Parameters set by the ._build() method
        self.GP_Rs1  = []
        self.qs1l1   = []

        self.ind_q2  = []
        self.ind_dq2 = []
        self.GP_Rs2  = []
        self.qs2l2   = []

        self.k = k
        self.c = c

    def _build(self, solids, param):
        # Solid 1
        s1 = solids[self.tag_S[0]]
        f1 = s1.frames[self.tag_F[0]]
        self.qs1l1   = f1.p
        self.ind_q1  = s1.ind_q
        self.ind_dq1 = s1.ind_dq
        self.GP_Rs1  = f1.position
        # Solid 2
        s2 = solids[self.tag_S[1]]
        f2 = s2.frames[self.tag_F[1]]
        self.qs2l2 = f2.p
        self.ind_q2 = s2.ind_q
        self.ind_dq2 = s2.ind_dq
        self.GP_Rs2 = f2.position

    def fun(self, t, y, matrices):
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Solid 1
        q1  = y[ind_q1]
        dq1 = y[ind_dq1]
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Quaternion
        q01   =  q1[3:]
        dq01  = dq1[3:]
        q02   =  q2[3:]
        dq02  = dq2[3:]
        q0l2  = quat_product(q02, self.qs2l2)
        q0l1  = quat_product(q01, self.qs1l1)
        R_OL1 = E_quat_plus(q0l1) @ E_quat_minus(q0l1).T
        ql1l2 = E_quat_plus(q0l1) @ q0l2

        # angular speed
        omega_12R0 = 2 * (E_quat_plus(q02) @ dq02 - E_quat_plus(q01) @ dq01)
        # Bushing force
        M_bushing = self.c * omega_12R0 + self.k * R_OL1 @ ql1l2
        # Virtual power
        P1 = virtual_power(zer3,  M_bushing, q1, GP_Rs1)
        P2 = virtual_power(zer3, -M_bushing, q2, GP_Rs2)
        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.B[ind_q2] += P2
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, matrices):
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Solid 1
        q1  = y[ind_q1]
        dq1 = y[ind_dq1]
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Quaternion
        q01   =  q1[3:]
        dq01  = dq1[3:]
        q02   =  q2[3:]
        dq02  = dq2[3:]
        q0l2  = quat_product(q02, self.qs2l2)
        q0l1  = quat_product(q01, self.qs1l1)
        R_OL1 = E_quat_plus(q0l1) @ E_quat_minus(q0l1).T
        ql1l2 = E_quat_plus(q0l1) @ q0l2
        ql1l2_comp = zer4.copy()
        ql1l2_comp[1:] = ql1l2
        d_ql1l2_q1 = - E_quat_plus(q0l2) @ quat_minus(self.qs1l1)
        d_ql1l2_q2 =   E_quat_plus(q0l1) @ quat_minus(self.qs2l2)

        # Angular speed
        omega_12R0 = 2 * (E_quat_plus(q02) @ dq02 - E_quat_plus(q01) @ dq01)

        d_omega_12R0_q1  =  2 * E_quat_plus(dq01)
        d_omega_12R0_q2  = -2 * E_quat_plus(dq02)
        d_omega_12R0_dq1 = -2 * E_quat_plus(q01)
        d_omega_12R0_dq2 =  2 * E_quat_plus(q02)
        # Bushing force
        M_bushing = self.k *  R_OL1 @ ql1l2 + self.c * omega_12R0

        d_M_q1  = self.k * (R_OL1 @ d_ql1l2_q1 + 2 * E_quat_plus(q0l1) @ quat_minus(ql1l2_comp) @ quat_minus(self.qs1l1)) + self.c * d_omega_12R0_q1
        d_M_q2  = self.k * R_OL1 @ d_ql1l2_q2 + self.c * d_omega_12R0_q2
        d_M_dq1 = self.c * d_omega_12R0_dq1
        d_M_dq2 = self.c * d_omega_12R0_dq2
        # Jacobian virtual power
        P1_q1  = jac_transformation_f_3D(zer3,  M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q1, GP_Rs1)
        P1_q2  = virtual_power(zer34,  d_M_q2, q1, GP_Rs1)
        P2_q1  = virtual_power(zer34, -d_M_q1, q2, GP_Rs2)
        P2_q2  = jac_transformation_f_3D(zer3, -M_bushing, GP_Rs2)
        P2_q2[:, 3:] += virtual_power(zer34, -d_M_q2, q2, GP_Rs2)

        P1_dq1 = virtual_power(zer34,  d_M_dq1, q1, GP_Rs1)
        P1_dq2 = virtual_power(zer34,  d_M_dq2, q1, GP_Rs1)
        P2_dq1 = virtual_power(zer34, -d_M_dq1, q2, GP_Rs2)
        P2_dq2 = virtual_power(zer34, -d_M_dq2, q2, GP_Rs2)
        # Matrix assembly
        matrices.F[np.ix_(ind_q1, ind_q1)]  += P1_q1
        matrices.F[np.ix_(ind_q1, ind_q2[3:])]  += P1_q2
        matrices.F[np.ix_(ind_q2, ind_q1[3:])]  += P2_q1
        matrices.F[np.ix_(ind_q2, ind_q2)]  += P2_q2

        matrices.F[np.ix_(ind_q1, ind_dq1[3:])] += P1_dq1
        matrices.F[np.ix_(ind_q1, ind_dq2[3:])] += P1_dq2
        matrices.F[np.ix_(ind_q2, ind_dq1[3:])] += P2_dq1
        matrices.F[np.ix_(ind_q2, ind_dq2[3:])] += P2_dq2
        return matrices

    def Static(self, y, lamb, matrices):
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        # Solid
        q1  = y[ind_q1]
        q2  = y[ind_q2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Quaternion
        q01   = q1[3:]
        q02   = q2[3:]
        q0l2  = quat_product(q02, self.qs2l2)
        q0l1  = quat_product(q01, self.qs1l1)
        R_OL1 = E_quat_plus(q0l1) @ E_quat_minus(q0l1).T
        ql1l2 = E_quat_plus(q0l1) @ q0l2
        ql1l2_comp = zer4.copy()
        ql1l2_comp[1:] = ql1l2
        d_ql1l2_q1 = -E_quat_plus(q0l2) @ quat_minus(self.qs1l1)
        d_ql1l2_q2 =  E_quat_plus(q0l1) @ quat_minus(self.qs2l2)

        # Bushing force
        M_bushing = R_OL1 @ (self.k * ql1l2)

        d_M_q1  = self.k * (R_OL1 @ d_ql1l2_q1 + 2 * E_quat_plus(q01) @ quat_minus(ql1l2_comp) @ quat_minus(self.qs1l1))
        d_M_q2  = self.k * R_OL1 @ d_ql1l2_q2
        # Virtual power
        P1 = virtual_power(zer3,  M_bushing, q1, GP_Rs1)
        P2 = virtual_power(zer3, -M_bushing, q2, GP_Rs2)

        P1_q1  = jac_transformation_f_3D(zer3,  M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q1, GP_Rs1)
        P1_q2  = virtual_power(zer34,  d_M_q2, q1, GP_Rs1)
        P2_q1  = virtual_power(zer34, -d_M_q1, q2, GP_Rs2)
        P2_q2  = jac_transformation_f_3D(zer3, -M_bushing, GP_Rs2)
        P2_q2[:, 3:] += virtual_power(zer34, -d_M_q2, q2, GP_Rs2)

        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.B[ind_q2] += P2
        matrices.A[np.ix_(ind_q1, ind_q1)]  += P1_q1
        matrices.A[np.ix_(ind_q1, ind_q2[3:])]  += P1_q2
        matrices.A[np.ix_(ind_q2, ind_q1[3:])]  += P2_q1
        matrices.A[np.ix_(ind_q2, ind_q2)]  += P2_q2
        return matrices

    def Newmark(self, t, y, lamb, matrices):
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Solid 1
        q1  = y[ind_q1]
        dq1 = y[ind_dq1]
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Quaternion
        q01   =  q1[3:]
        dq01  = dq1[3:]
        q02   =  q2[3:]
        dq02  = dq2[3:]
        q0l2  = quat_product(q02, self.qs2l2)
        q0l1  = quat_product(q01, self.qs1l1)
        Rot_1 = rotation(q0l1)
        ql1l2 = quat_product(quat_conjugate(q0l1), q0l2)
        d_ql1l2_q1 = quat_minus(q0l2) @ quat_plus( self.qs1l1).T @ MatConj
        d_ql1l2_q2 = quat_plus( q0l1).T @ quat_minus(self.qs2l2)

        # Angular speed
        omega_12R0 = 2 * (E_quat_plus(q02) @ dq02 - E_quat_plus(q01) @ dq01)

        d_omega_12R0_q1  =  2 * E_quat_plus(dq01)
        d_omega_12R0_q2  = -2 * E_quat_plus(dq02)
        d_omega_12R0_dq1 = -2 * E_quat_plus(q01)
        d_omega_12R0_dq2 =  2 * E_quat_plus(q02)
        # Bushing force
        M_bushing_loc = zer4.copy()
        M_bushing_loc[1:] = self.k * ql1l2[1:] + self.c * omega_12R0
        M_bushing = Rot_1 @ M_bushing_loc[1:]

        d_M_q1  = Rot_1 @ (self.k * d_ql1l2_q1[1:] + self.c * d_omega_12R0_q1)\
            + 2 * E_quat_plus(q0l1) @ quat_minus(M_bushing_loc) @ quat_minus(self.qs1l1) / (q0l1 @ q0l1)  \
            - 2 * np.outer(M_bushing, q0l1) @ quat_minus(self.qs1l1) / (q0l1 @ q0l1)
        d_M_q2  = Rot_1 @ (self.k * d_ql1l2_q2[1:]
                                    + self.c * d_omega_12R0_q2)
        d_M_dq1 = Rot_1 @ (self.c * d_omega_12R0_dq1)
        d_M_dq2 = Rot_1 @ (self.c * d_omega_12R0_dq2)
        # Virtual power
        P1 = virtual_power(zer3,  M_bushing, q1, GP_Rs1)
        P2 = virtual_power(zer3, -M_bushing, q2, GP_Rs2)
        # Jacobian virtual power
        P1_q1  = jac_transformation_f_3D(zer3,  M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q1, GP_Rs1)
        P1_q2  = virtual_power(zer34,  d_M_q2, q1, GP_Rs1)
        P2_q1  = virtual_power(zer34, -d_M_q1, q2, GP_Rs2)
        P2_q2  = jac_transformation_f_3D(zer3, -M_bushing, GP_Rs2)
        P2_q2[:, 3:] += virtual_power(zer34, -d_M_q2, q2, GP_Rs2)

        P1_dq1 = virtual_power(zer34,  d_M_dq1, q1, GP_Rs1)
        P1_dq2 = virtual_power(zer34,  d_M_dq2, q1, GP_Rs1)
        P2_dq1 = virtual_power(zer34, -d_M_dq1, q2, GP_Rs2)
        P2_dq2 = virtual_power(zer34, -d_M_dq2, q2, GP_Rs2)
        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.B[ind_q2] += P2

        matrices.F[np.ix_(ind_q1, ind_q1)]  += P1_q1
        matrices.F[np.ix_(ind_q1, ind_q2[3:])]  += P1_q2
        matrices.F[np.ix_(ind_q2, ind_q1[3:])]  += P2_q1
        matrices.F[np.ix_(ind_q2, ind_q2)]  += P2_q2

        matrices.F[np.ix_(ind_q1, ind_dq1[3:])] += P1_dq1
        matrices.F[np.ix_(ind_q1, ind_dq2[3:])] += P1_dq2
        matrices.F[np.ix_(ind_q2, ind_dq1[3:])] += P2_dq1
        matrices.F[np.ix_(ind_q2, ind_dq2[3:])] += P2_dq2
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = Bushing_M_2s()
        i._copy(self)
        i.ind_c  = self.ind_c

        i.GP_Rs1 = self.GP_Rs1
        i.qs1l1  = self.qs1l1

        i.ind_q2  = self.ind_q2
        i.ind_dq2 = self.ind_dq2
        i.GP_Rs2 = self.GP_Rs2
        i.qs2l2  = self.qs2l2

        i.k      = self.k
        i.c      = self.c



        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)

        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)
        s += ".qs1l1  = {}\n".format(self.qs1l1)

        s += ".ind_q2 \t = {}\n".format(self.ind_q2)
        s += ".ind_dq2  = {}\n".format(self.ind_dq2)
        s += ".GP_Rs2  = {}\n".format(self.GP_Rs2)
        s += ".qs2l2  = {}\n".format(self.qs2l2)

        s += ".k  = {}\n".format(self.k)
        s += ".c  = {}\n".format(self.c)
        return s


class Bushing_F_1sFix(Interaction):                                             ## Mal défini
    def __init__(self, tag_S="tag_S1", tag_F="tag_F1", OP_R0=zer3, k=1, c=1):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Position of ball center in the galilean frame
        self.OP_R0 = OP_R0
        # Parameters set by the ._build() method
        self.GP_Rs1  = []

        self.k = k
        self.c = c

    def _build(self, solids, param):
        # Solid
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.ind_q1 = s.ind_q
        self.ind_dq1 = s.ind_dq
        self.GP_Rs1 = f.position

    def fun(self, t, y, matrices):
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        # Solid
        q  = y[ind_q1]
        dq = y[ind_dq1]

        GP_Rs1 = self.GP_Rs1

        # Position and Velocity term d_AB
        AB   = position(q, GP_Rs1) - self.OP_R0
        d_AB = velocity(q, dq, GP_Rs1)
        # Bushing force
        F_bushing = -self.k * AB - self.c * d_AB
        # Virtual power
        P = virtual_power(F_bushing, zer3, q, GP_Rs1)
        # Matrix assembly
        matrices.B[ind_q1] += P
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, matrices):
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        # Solid 1
        q = y[ind_q1]
        dq = y[ind_dq1]

        GP_Rs1 = self.GP_Rs1

        # Position and Velocity term d_AB
        AB   = position(q, GP_Rs1) - self.OP_R0
        d_AB = velocity(q, dq, GP_Rs1)

        d_AB_q  = transformation_v_3D(q, GP_Rs1)
        d_dAB_q = jac_transformation_a_3D(dq, GP_Rs1)

        # Bushing force
        F_bushing = -self.k * AB - self.c * d_AB

        d_F_q  = -self.k * d_AB_q - self.c * d_dAB_q
        d_F_dq = -self.c * d_AB_q
        # Jacobian virtual power
        P_q  = virtual_power( d_F_q, zer37, q, GP_Rs1) \
            + jac_transformation_f_3D(F_bushing, zer3, GP_Rs1)
        P_dq = virtual_power( d_F_dq, zer37, q, GP_Rs1)
        # Matrix assembly
        matrices.F[np.ix_(ind_q1, ind_q1)]  += P_q
        matrices.F[np.ix_(ind_q1, ind_dq1)] += P_dq
        return matrices

    def Static(self, y, lamb, matrices):
        # Indexes
        ind_q1  = self.ind_q1[:7]
        # Solid
        q  = y[ind_q1]

        GP_Rs1 = self.GP_Rs1

        d_AB_q1  = transformation_v_3D(q,  GP_Rs1)

        # Position term d_AB
        AB   = position(q, GP_Rs1) - self.OP_R0
        # Bushing force
        F_bushing = - self.k * AB
        d_F_q1  = -self.k * d_AB_q1
        # Virtual power
        P1 = virtual_power(F_bushing, zer3, q, GP_Rs1)

        P1_q1  = virtual_power( d_F_q1, zer37, q, GP_Rs1) \
            + jac_transformation_f_3D( F_bushing, zer3, GP_Rs1)

        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.A[np.ix_(ind_q1, ind_q1)]  += P1_q1
        return matrices

    def Newmark(self, t, y, lamb, matrices):
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        # Solid 1
        q = y[ind_q1]
        dq = y[ind_dq1]

        GP_Rs1 = self.GP_Rs1

        # Position and Velocity term d_AB
        AB   = position(q, GP_Rs1) - self.OP_R0
        d_AB = velocity(q, dq, GP_Rs1)

        d_AB_q  = transformation_v_3D(q, GP_Rs1)
        d_dAB_q = transformation_v_3D(dq, GP_Rs1)
        d_dAB_q[:, :3] = 0

        # Bushing force
        F_bushing = -self.k * AB - self.c * d_AB

        d_F_q  = -self.k * d_AB_q - self.c * d_dAB_q
        d_F_dq = -self.c * d_AB_q
        # Virtual power
        P = virtual_power(F_bushing, zer3, q, GP_Rs1)
        # Jacobian virtual power
        P_q  = virtual_power( d_F_q, zer37, q, GP_Rs1) \
            + jac_transformation_f_3D(F_bushing, zer3, GP_Rs1)
        P_dq = virtual_power( d_F_dq, zer37, q, GP_Rs1)
        # Matrix assembly
        matrices.B[ind_q1] += P

        matrices.F[np.ix_(ind_q1, ind_q1)]  += P_q
        matrices.F[np.ix_(ind_q1, ind_dq1)] += P_dq
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = Bushing_F_1sFix()
        i._copy(self)
        i.ind_c  = self.ind_c
        i.OP_R0  = self.OP_R0

        i.GP_Rs1  = self.GP_Rs1

        i.k      = self.k
        i.c      = self.c

        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)
        s += ".OP_R0 \t = {}\n".format(self.OP_R0)

        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)

        s += ".k  = {}\n".format(self.k)
        s += ".c  = {}\n".format(self.c)
        return s


class Bushing_M_1sFix(Interaction):
    def __init__(self, tag_S="tag_S1", tag_F="tag_F1", R_0L=I_3, k=1, c=1):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Parameters set by the ._build() method
        self.GP_Rs1 = []
        self.qs1l1  = []
        self.R_0L   = R_0L
        self.q0L    = rotation_inv(R_0L)

        self.k = k
        self.c = c

    def _build(self, solids, param):
        # Solid
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.qs1l1 = f.p
        self.ind_q1 = s.ind_q
        self.ind_dq1 = s.ind_dq
        self.GP_Rs1 = f.position

    def fun(self, t, y, matrices):
        # Indexes
        ind_q  = self.ind_q1[:7]
        ind_dq = self.ind_dq1[:7]
        # Solid
        q  = y[ind_q]
        dq = y[ind_dq]
        GP_Rs1 = self.GP_Rs1

        q01  = q[3:]
        dq01 = dq[3:]
        q0l1 = E_quat_plus(self.q0L) @ quat_product(q01, self.qs1l1)

        # angular speed
        omega_12R0 = 2 * E_quat_plus(q01) @ dq01
        # Bushing force
        M_bushing = - (self.c * omega_12R0 + self.k * self.R_0L @ q0l1)
        # Virtual power
        P = virtual_power(zer3, M_bushing, q, GP_Rs1)
        # Matrix assembly
        matrices.B[ind_q] += P
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, matrices):
        # Indexes
        ind_q  = self.ind_q1[:7]
        ind_dq = self.ind_dq1[:7]
        # Solid 1
        q  = y[ind_q]
        dq = y[ind_dq]

        GP_Rs1 = self.GP_Rs1

        q01  = q[3:]
        dq01 = dq[3:]
        d_q0l1_q1 = E_quat_plus(self.q0L) @ quat_minus(self.qs1l1)
        q0l1 = d_q0l1_q1 @ q01


        # Angular speed
        omega_12R0 = 2 * E_quat_plus(q01) @ dq01

        d_omega_12R0_q1  = -2 * E_quat_plus(dq01)
        d_omega_12R0_dq1 =  2 * E_quat_plus(q01)

        # Bushing force
        M_bushing = - (self.k * self.R_0L @ q0l1 + self.c * omega_12R0)

        d_M_q1  = - (self.k * self.R_0L @ d_q0l1_q1 + self.c * d_omega_12R0_q1)
        d_M_dq1 = - (self.c * d_omega_12R0_dq1)

        # Jacobian virtual power
        P1_q1  = jac_transformation_f_3D(zer3, M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q, GP_Rs1)
        P1_dq1 = virtual_power(zer34,  d_M_dq1, q, GP_Rs1)

        # Matrix assembly
        matrices.F[np.ix_(ind_q, ind_q)]  += P1_q1
        matrices.F[np.ix_(ind_q, ind_dq[3:])] += P1_dq1
        return matrices

    def Static(self, y, lamb, matrices):
        # Indexes
        ind_q1  = self.ind_q1[:7]
        # Solid
        q1  = y[ind_q1]

        GP_Rs1 = self.GP_Rs1

        # Quaternion
        q01   = q1[3:]
        d_q0l1_q1 = E_quat_plus(self.q0L) @ quat_minus(self.qs1l1)
        q0l1 = d_q0l1_q1 @ q01

        # Bushing force
        M_bushing = - (self.k * self.R_0L @ q0l1)

        d_M_q1  = - (self.k * self.R_0L @ d_q0l1_q1)
        # Virtual power
        P1 = virtual_power(zer3,  M_bushing, q1, GP_Rs1)

        P1_q1  = jac_transformation_f_3D(zer3, M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q1, GP_Rs1)

        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.A[np.ix_(ind_q1, ind_q1)]  += P1_q1
        return matrices

    def Newmark(self, t, y, lamb, matrices):
        # Indexes
        ind_q  = self.ind_q1[:7]
        ind_dq = self.ind_dq1[:7]
        # Solid 1
        q  = y[ind_q]
        dq = y[ind_dq]

        GP_Rs1 = self.GP_Rs1

        q01  = q[3:]
        dq01 = dq[3:]
        q0l1 = quat_product(q01, self.qs1l1)

        d_q0l1_q1 = quat_minus(self.qs1l1)

        # Angular speed
        omega_12R0 = 2 * E_quat_plus(q01) @ dq01

        d_omega_12R0_q1  = -2 * E_quat_plus(dq01)
        d_omega_12R0_dq1 =  2 * E_quat_plus(q01)

        # Bushing force
        M_bushing = - (self.k * q0l1[1:] + self.c * omega_12R0)

        d_M_q1  = - (self.k * d_q0l1_q1[1:] + self.c * d_omega_12R0_q1)
        d_M_dq1 = - (self.c * d_omega_12R0_dq1)

        # Virtual power
        P = virtual_power(zer3, M_bushing, q, GP_Rs1)

        # Jacobian virtual power
        P1_q1  = jac_transformation_f_3D(zer3, M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q, GP_Rs1)
        P1_dq1 = virtual_power(zer34,  d_M_dq1, q, GP_Rs1)

        # Matrix assembly
        matrices.B[ind_q] += P

        matrices.F[np.ix_(ind_q, ind_q)]  += P1_q1
        matrices.F[np.ix_(ind_q, ind_dq[3:])] += P1_dq1
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = Bushing_M_1sFix()
        i._copy(self)
        i.ind_c  = self.ind_c
        i.R_0L   = self.R_0L
        i.q0L    = self.q0L

        i.GP_Rs1  = self.GP_Rs1
        i.qs1l1  = self.qs1l1

        i.k      = self.k
        i.c      = self.c
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)
        s += ".q0L  = {}\n".format(self.q0L)
        s += ".R_0L  = {}\n".format(self.R_0L)

        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)
        s += ".qs1l1  = {}\n".format(self.qs1l1)

        s += ".k  = {}\n".format(self.k)
        s += ".c  = {}\n".format(self.c)
        return s
