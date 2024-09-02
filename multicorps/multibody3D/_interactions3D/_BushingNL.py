# -*- coding: utf-8 -*-
"""
Created on Wed Feb  7 15:07:46 2024

@author: mathe
"""

import numpy as np
from .._utils3D import velocity, position, virtual_power, quat_product, zer4, \
    I_3, I_4, zer3, zer33, zer34, zer37, MatConj, d_rotation, interpol_aug, dico_seach_aug,\
    quat_conjugate, E_quat_plus, rotation, quat_minus, quat_plus, projection_inv, rotation_inv,\
    transformation_v_3D, transformation_a_3D, jac_transformation_f_3D, jac_transformation_a_3D, khi_1, E_quat_minus
from .._interaction3D import Interaction

Nul_k = {'x_dep': np.array([-1, 1]), 'y_dep': np.array([-1, 1]), 'z_dep': np.array([-1, 1]), 'x_F': np.zeros((2)), 'y_F': np.zeros((2)), 'z_F': np.zeros((2))}
Nul_c = {'x_dep': np.array([-1, 1]), 'y_dep': np.array([-1, 1]), 'z_dep': np.array([-1, 1]), 'x_F': np.zeros((2)), 'y_F': np.zeros((2)), 'z_F': np.zeros((2))}

class BushingNL_F_2s(Interaction):
    def __init__(self, tag_S=["tag_S1", "tag_S2"], tag_F=["tag_F1", "tag_F2"],
                 k=Nul_k, c=Nul_c):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Parameters set by the ._build() method
        self.GP_Rs1  = []
        self.R_1L    = []

        self.ind_q2  = []
        self.ind_dq2 = []
        self.GP_Rs2  = []

        self.kx_dep = k['x_dep']
        self.kx_F   = k['x_F']
        self.kx_dF  = np.diff(k['x_F']) / np.diff(k['x_dep'])
        self.ky_dep = k['y_dep']
        self.ky_F   = k['y_F']
        self.ky_dF  = np.diff(k['y_F']) / np.diff(k['y_dep'])
        self.kz_dep = k['z_dep']
        self.kz_F   = k['z_F']
        self.kz_dF  = np.diff(k['z_F']) / np.diff(k['z_dep'])

        self.cx_dep = c['x_dep']
        self.cx_F   = c['x_F']
        self.cx_dF  = np.diff(c['x_F']) / np.diff(c['x_dep'])
        self.cy_dep = c['y_dep']
        self.cy_F   = c['y_F']
        self.cy_dF  = np.diff(c['x_F']) / np.diff(c['x_dep'])
        self.cz_dep = c['z_dep']
        self.cz_F   = c['z_F']
        self.cz_dF  = np.diff(c['x_F']) / np.diff(c['x_dep'])

    def _build(self, solids, param):
        # Solid 1
        s1 = solids[self.tag_S[0]]
        f1 = s1.frames[self.tag_F[0]]
        self.ind_q1 = s1.ind_q
        self.ind_dq1 = s1.ind_dq
        self.GP_Rs1 = f1.position
        self.R_1L = rotation(f1.p)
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
        dq1 = y[ind_dq1]
        q01  =  q1[3:]
        dq01 = dq1[3:]
        q01_et = quat_conjugate(q01)
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        R10    =     E_quat_plus(q01) @ E_quat_minus(q01).T
        dR10   = 2 * E_quat_plus(q01) @ E_quat_minus(dq01).T

        # Position and Velocity term d_AB
        GaB    = position(q2, GP_Rs2) - q1[:3]
        d_GaB  = velocity(q2, dq2, GP_Rs2) - dq1[:3]
        AB_L   = self.R_1L.T @ (0.5 * khi_1(q01_et, GaB) @ q01_et - GaB - GP_Rs1)
        d_AB_L = self.R_1L.T @ (khi_1(q01_et, GaB) @ MatConj @ dq01
                                + 0.5 * khi_1(q01_et, d_GaB) @ q01_et - d_GaB)
        # Bushing force
        Force = np.zeros((3), dtype=y.dtype)
        Force[0] = interpol_aug(self.kx_dep, self.kx_F, AB_L[0]) + interpol_aug(self.cx_dep, self.cx_F, d_AB_L[0])
        Force[1] = interpol_aug(self.ky_dep, self.ky_F, AB_L[1]) + interpol_aug(self.cy_dep, self.cy_F, d_AB_L[1])
        Force[2] = interpol_aug(self.kz_dep, self.kz_F, AB_L[2]) + interpol_aug(self.cz_dep, self.cz_F, d_AB_L[2])
        F_bushing = R10 @ self.R_1L @ Force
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
        q1   = y[ind_q1]
        q01  =  q1[3:]
        q1_et = projection_inv(I_3) @ q1
        q01_et = q1_et[3:]

        dq1  = y[ind_dq1]
        dq01 = dq1[3:]
        dq1_et = projection_inv(I_3) @ dq1
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        R10    =     E_quat_plus(q01) @ E_quat_minus(q01).T
        R_0L1  = R10 @ self.R_1L
        dR10   = 2 * E_quat_plus(q01) @ E_quat_minus(dq01).T
        A = R10 + (q01 @ q01 - 1) * I_3
        B = dR10 + 2 * (q01 @ dq01) * I_3

        # Position and Velocity term d_AB
        GaB    = position(q2, GP_Rs2) - q1[:3]
        d_GaB  = velocity(q2, dq2, GP_Rs2) - dq1[:3]
        AB_L   = self.R_1L.T @ (0.5 * khi_1(q01_et, GaB) @ q01_et - GaB - GP_Rs1)
        d_AB_L = self.R_1L.T @ (khi_1(q01_et, GaB) @ MatConj @ dq01
                                + 0.5 * khi_1(q01_et, d_GaB) @ q01_et - d_GaB)

        d_AB_q1  = self.R_1L.T @ transformation_v_3D(q1_et, GaB) @ projection_inv(-A)
        d_AB_q2  = self.R_1L.T @ A.T @ (transformation_v_3D(q2,  GP_Rs2))
        d_dAB_q1 = self.R_1L.T @ (jac_transformation_a_3D(dq1_et, GaB)
                                  + transformation_v_3D(q1_et,  d_GaB)) @ projection_inv(-B)
        d_dAB_q2 = self.R_1L.T @ (A.T @ jac_transformation_a_3D(dq2, GP_Rs2)
                                  + B.T @ transformation_v_3D(q2, GP_Rs2))
        # Bushing force
        Force = np.zeros((3))
        Force[0] = interpol_aug(self.kx_dep, self.kx_F, AB_L[0]) + interpol_aug(self.cx_dep, self.cx_F, d_AB_L[0])
        Force[1] = interpol_aug(self.ky_dep, self.ky_F, AB_L[1]) + interpol_aug(self.cy_dep, self.cy_F, d_AB_L[1])
        Force[2] = interpol_aug(self.kz_dep, self.kz_F, AB_L[2]) + interpol_aug(self.cz_dep, self.cz_F, d_AB_L[2])
        F_bushing_1 = zer4.copy()
        F_bushing_1[1:] = self.R_1L @ Force
        F_bushing = R10 @ F_bushing_1[1:]

        draid = np.zeros((3))
        draid[0] = dico_seach_aug(self.kx_dep, self.kx_dF, AB_L[0])
        draid[1] = dico_seach_aug(self.ky_dep, self.ky_dF, AB_L[1])
        draid[2] = dico_seach_aug(self.kz_dep, self.kz_dF, AB_L[2])
        damor = np.zeros((3))
        damor[0] = dico_seach_aug(self.cx_dep, self.cx_dF, d_AB_L[0])
        damor[1] = dico_seach_aug(self.cy_dep, self.cy_dF, d_AB_L[1])
        damor[2] = dico_seach_aug(self.cz_dep, self.cz_dF, d_AB_L[2])

        d_F_q1  = R_0L1 @ (draid * d_AB_q1.T + damor * d_dAB_q1.T).T
        d_F_q1[:, 3:] += 2 * E_quat_plus(q01) @ quat_minus(F_bushing_1)
        d_F_q2  = R_0L1 @ (draid * d_AB_q2.T + damor * d_dAB_q2.T).T
        d_F_dq1 = R_0L1 @ (damor * d_AB_q1.T).T
        d_F_dq2 = R_0L1 @ (damor * d_AB_q2.T).T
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
        q01  =  q1[3:]
        q1_et = projection_inv(I_3) @ q1
        q01_et = q1_et[3:]
        q2  = y[ind_q2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        R10    =     E_quat_plus(q01) @ E_quat_minus(q01).T
        R_0L1  = R10 @ self.R_1L
        A = R10 + (q01 @ q01 - 1) * I_3

        # Position term d_AB
        GaB    = position(q2, GP_Rs2) - q1[:3]
        AB_L   = self.R_1L.T @ (0.5 * khi_1(q01_et, GaB) @ q01_et - GaB - GP_Rs1)
        d_AB_q1  = self.R_1L.T @ transformation_v_3D(q1_et, GaB) @ projection_inv(-A)
        d_AB_q2  = self.R_1L.T @ A.T @ (transformation_v_3D(q2,  GP_Rs2))

        # Bushing force
        Force = np.zeros((3))
        Force[0] = interpol_aug(self.kx_dep, self.kx_F, AB_L[0])
        Force[1] = interpol_aug(self.ky_dep, self.ky_F, AB_L[1])
        Force[2] = interpol_aug(self.kz_dep, self.kz_F, AB_L[2])
        F_bushing_1 = zer4.copy()
        F_bushing_1[1:] = self.R_1L @ Force
        F_bushing = R10 @ F_bushing_1[1:]

        draid = np.zeros((3))
        draid[0] = dico_seach_aug(self.kx_dep, self.kx_dF, AB_L[0])
        draid[1] = dico_seach_aug(self.ky_dep, self.ky_dF, AB_L[1])
        draid[2] = dico_seach_aug(self.kz_dep, self.kz_dF, AB_L[2])

        d_F_q1  = R_0L1 @ (draid * d_AB_q1.T).T
        d_F_q1[:, 3:] += 2 * E_quat_plus(q01) @ quat_minus(F_bushing_1)
        d_F_q2  = R_0L1 @ (draid * d_AB_q2.T).T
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
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = BushingNL_F_2s()
        i._copy(self)
        i.ind_c   = self.ind_c

        i.GP_Rs1  = self.GP_Rs1
        i.R_1L    = self.R_1L

        i.ind_q2  = self.ind_q2
        i.ind_dq2 = self.ind_dq2
        i.GP_Rs2  = self.GP_Rs2

        i.kx_dep = self.kx_dep.copy()
        i.ky_dep = self.ky_dep.copy()
        i.kz_dep = self.kz_dep.copy()
        i.kx_F   = self.kx_F.copy()
        i.ky_F   = self.ky_F.copy()
        i.kz_F   = self.kz_F.copy()
        i.kx_dF  = self.kx_dF.copy()
        i.ky_dF  = self.ky_dF.copy()
        i.kz_dF  = self.kz_dF.copy()

        i.cx_dep = self.cx_dep.copy()
        i.cy_dep = self.cy_dep.copy()
        i.cz_dep = self.cz_dep.copy()
        i.cx_F   = self.cx_F.copy()
        i.cy_F   = self.cy_F.copy()
        i.cz_F   = self.cz_F.copy()
        i.cx_dF  = self.cx_dF.copy()
        i.cy_dF  = self.cy_dF.copy()
        i.cz_dF  = self.cz_dF.copy()

        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)

        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)
        s += ".R_1L  = {}\n".format(self.R_1L)

        s += ".ind_q2 \t = {}\n".format(self.ind_q2)
        s += ".ind_dq2  = {}\n".format(self.ind_dq2)
        s += ".GP_Rs2  = {}\n".format(self.GP_Rs2)

        s += ".k.x_dep  = {}\n".format(self.kx_dep)
        s += ".k.y_dep  = {}\n".format(self.ky_dep)
        s += ".k.z_dep  = {}\n".format(self.kz_dep)
        s += ".k.x_F  = {}\n".format(self.kx_F)
        s += ".k.y_F  = {}\n".format(self.ky_F)
        s += ".k.z_F  = {}\n".format(self.kz_F)
        s += ".k.x_dF  = {}\n".format(self.kx_dF)
        s += ".k.y_dF  = {}\n".format(self.ky_dF)
        s += ".k.z_dF  = {}\n".format(self.kz_dF)

        s += ".c.x_dep  = {}\n".format(self.cx_dep)
        s += ".c.y_dep  = {}\n".format(self.cy_dep)
        s += ".c.z_dep  = {}\n".format(self.cz_dep)
        s += ".c.x_F  = {}\n".format(self.cx_F)
        s += ".c.y_F  = {}\n".format(self.cy_F)
        s += ".c.z_F  = {}\n".format(self.cz_F)
        s += ".c.x_dF  = {}\n".format(self.cx_dF)
        s += ".c.y_dF  = {}\n".format(self.cy_dF)
        s += ".c.z_dF  = {}\n".format(self.cz_dF)
        return s


class BushingNL_M_2s(Interaction):
    def __init__(self, tag_S=["tag_S1", "tag_S2"], tag_F=["tag_F1", "tag_F2"],
                 k=Nul_k, c=Nul_k):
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

        self.kx_dep = k['x_dep']
        self.kx_F   = k['x_F']
        self.kx_dF  = np.diff(k['x_F']) / np.diff(k['x_dep'])
        self.ky_dep = k['y_dep']
        self.ky_F   = k['y_F']
        self.ky_dF  = np.diff(k['y_F']) / np.diff(k['y_dep'])
        self.kz_dep = k['z_dep']
        self.kz_F   = k['z_F']
        self.kz_dF  = np.diff(k['z_F']) / np.diff(k['z_dep'])

        self.cx_dep = c['x_dep']
        self.cx_F   = c['x_F']
        self.cx_dF  = np.diff(c['x_F']) / np.diff(c['x_dep'])
        self.cy_dep = c['y_dep']
        self.cy_F   = c['y_F']
        self.cy_dF  = np.diff(c['x_F']) / np.diff(c['x_dep'])
        self.cz_dep = c['z_dep']
        self.cz_F   = c['z_F']
        self.cz_dF  = np.diff(c['x_F']) / np.diff(c['x_dep'])

    def _build(self, solids, param):
        # Solid 1
        s1 = solids[self.tag_S[0]]
        f1 = s1.frames[self.tag_F[0]]
        self.qs1l1 = f1.p
        self.ind_q1 = s1.ind_q
        self.ind_dq1 = s1.ind_dq
        self.GP_Rs1 = f1.position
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
        q01   =  q1[3:]
        dq01  = dq1[3:]
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]
        q02   =  q2[3:]
        dq02  = dq2[3:]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Quaternion
        q0l2  = quat_product(q02, self.qs2l2)
        q0l1  = quat_product(q01, self.qs1l1)
        R_0L1 = E_quat_plus(q0l1) @ E_quat_minus(q0l1).T
        ql1l2 = E_quat_plus(q0l1) @ q0l2

        # angular speed
        omega_12RL = 2 * R_0L1.T @ (E_quat_plus(q02) @ dq02 - E_quat_plus(q01) @ dq01)
        # Bushing force
        Moment = np.zeros((3), dtype=y.dtype)
        Moment[0] = interpol_aug(self.kx_dep, self.kx_F, ql1l2[0]) + interpol_aug(self.cx_dep, self.cx_F, omega_12RL[0])
        Moment[1] = interpol_aug(self.ky_dep, self.ky_F, ql1l2[1]) + interpol_aug(self.cy_dep, self.cy_F, omega_12RL[1])
        Moment[2] = interpol_aug(self.kz_dep, self.kz_F, ql1l2[2]) + interpol_aug(self.cz_dep, self.cz_F, omega_12RL[2])
        M_bushing = R_0L1 @ Moment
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
        q1   = y[ind_q1]
        dq1  = y[ind_dq1]
        q01  =  q1[3:]
        dq01 = dq1[3:]
        R10  = rotation(q01)
        # Solid 2
        q2   = y[ind_q2]
        dq2  = y[ind_dq2]
        q02  =  q2[3:]
        dq02 = dq2[3:]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Quaternion
        q0l2  = quat_product(q02, self.qs2l2)
        q0l1  = quat_product(q01, self.qs1l1)
        R_0L1  = E_quat_plus(q0l1) @ E_quat_minus(q0l1).T
        d_ql1l2_q1 = -E_quat_plus(q0l2) @ quat_minus( self.qs1l1)
        d_ql1l2_q2 =  E_quat_plus(q0l1) @ quat_minus(self.qs2l2)
        ql1l2 = d_ql1l2_q2 @ q02

        # Angular speed
        omega_12R0 = zer4.copy()
        omega_12R0[1:] = 2 * (E_quat_plus(q02) @ dq02 - E_quat_plus(q01) @ dq01)
        omega_12RL = R_0L1.T @ omega_12R0[1:]

        d_omega_12RL_q1  =  2 * R_0L1.T @ E_quat_plus(dq01) + 2 * E_quat_minus(q0l1) @ quat_plus(omega_12R0) @ quat_minus(self.qs1l1)
        d_omega_12RL_q2  = -2 * R_0L1.T @ E_quat_plus(dq02)
        d_omega_12RL_dq1 = -2 * R_0L1.T @ E_quat_plus(q01)
        d_omega_12RL_dq2 =  2 * R_0L1.T @ E_quat_plus(q02)
        # Bushing force
        Moment = np.zeros((4))
        Moment[1] = interpol_aug(self.kx_dep, self.kx_F, ql1l2[0]) + interpol_aug(self.cx_dep, self.cx_F, omega_12RL[0])
        Moment[2] = interpol_aug(self.ky_dep, self.ky_F, ql1l2[1]) + interpol_aug(self.cy_dep, self.cy_F, omega_12RL[1])
        Moment[3] = interpol_aug(self.kz_dep, self.kz_F, ql1l2[2]) + interpol_aug(self.cz_dep, self.cz_F, omega_12RL[2])
        M_bushing = R_0L1 @ Moment[1:]

        draid = np.zeros((3))
        draid[0] = dico_seach_aug(self.kx_dep, self.kx_dF, ql1l2[0])
        draid[1] = dico_seach_aug(self.ky_dep, self.ky_dF, ql1l2[1])
        draid[2] = dico_seach_aug(self.kz_dep, self.kz_dF, ql1l2[2])
        damor = np.zeros((3))
        damor[0] = dico_seach_aug(self.cx_dep, self.cx_dF, omega_12RL[0])
        damor[1] = dico_seach_aug(self.cy_dep, self.cy_dF, omega_12RL[1])
        damor[2] = dico_seach_aug(self.cz_dep, self.cz_dF, omega_12RL[2])

        d_M_q1  = R_0L1 @ (draid * d_ql1l2_q1.T + damor * d_omega_12RL_q1.T).T \
                + 2 * E_quat_plus(q0l1) @ quat_minus(Moment) @ quat_minus(self.qs1l1)
        d_M_q2  = R_0L1 @ (draid * d_ql1l2_q2.T + damor * d_omega_12RL_q2.T).T
        d_M_dq1 = R_0L1 @ (damor * d_omega_12RL_dq1.T).T
        d_M_dq2 = R_0L1 @ (damor * d_omega_12RL_dq2.T).T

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
        q01   = q1[3:]
        q02   = q2[3:]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Quaternion
        q0l2  = quat_product(q02, self.qs2l2)
        q0l1  = quat_product(q01, self.qs1l1)
        Rot_1 = E_quat_plus(q0l1) @ E_quat_minus(q0l1).T
        d_ql1l2_q1 = -E_quat_plus(q0l2) @ quat_minus( self.qs1l1)
        d_ql1l2_q2 =  E_quat_plus(q0l1) @ quat_minus(self.qs2l2)
        ql1l2 = d_ql1l2_q2 @ q02

        # Bushing force
        Moment = np.zeros((3), dtype=y.dtype)
        Moment[0] = interpol_aug(self.kx_dep, self.kx_F, ql1l2[0])
        Moment[1] = interpol_aug(self.ky_dep, self.ky_F, ql1l2[1])
        Moment[2] = interpol_aug(self.kz_dep, self.kz_F, ql1l2[2])
        M_bushing = Rot_1 @ Moment
        M_bushing_loc = zer4.copy()
        M_bushing_loc[1:] = Moment

        draid = np.zeros((3))
        draid[0] = dico_seach_aug(self.kx_dep, self.kx_dF, ql1l2[0])
        draid[1] = dico_seach_aug(self.ky_dep, self.ky_dF, ql1l2[1])
        draid[2] = dico_seach_aug(self.kz_dep, self.kz_dF, ql1l2[2])

        d_M_q1  = Rot_1 @ (draid * d_ql1l2_q1.T).T \
                + 2 * E_quat_plus(q0l1) @ quat_minus(M_bushing_loc) @ quat_minus(self.qs1l1)
        d_M_q2  = Rot_1 @ (draid * d_ql1l2_q2.T).T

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
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = BushingNL_M_2s()
        i._copy(self)
        i.ind_c  = self.ind_c

        i.GP_Rs1 = self.GP_Rs1
        i.qs1l1  = self.qs1l1

        i.ind_q2  = self.ind_q2
        i.ind_dq2 = self.ind_dq2
        i.GP_Rs2 = self.GP_Rs2
        i.qs2l2  = self.qs2l2

        i.kx_dep = self.kx_dep.copy()
        i.ky_dep = self.ky_dep.copy()
        i.kz_dep = self.kz_dep.copy()
        i.kx_F   = self.kx_F.copy()
        i.ky_F   = self.ky_F.copy()
        i.kz_F   = self.kz_F.copy()
        i.kx_dF  = self.kx_dF.copy()
        i.ky_dF  = self.ky_dF.copy()
        i.kz_dF  = self.kz_dF.copy()

        i.cx_dep = self.cx_dep.copy()
        i.cy_dep = self.cy_dep.copy()
        i.cz_dep = self.cz_dep.copy()
        i.cx_F   = self.cx_F.copy()
        i.cy_F   = self.cy_F.copy()
        i.cz_F   = self.cz_F.copy()
        i.cx_dF  = self.cx_dF.copy()
        i.cy_dF  = self.cy_dF.copy()
        i.cz_dF  = self.cz_dF.copy()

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

        s += ".k.x_dep  = {}\n".format(self.kx_dep)
        s += ".k.y_dep  = {}\n".format(self.ky_dep)
        s += ".k.z_dep  = {}\n".format(self.kz_dep)
        s += ".k.x_F  = {}\n".format(self.kx_F)
        s += ".k.y_F  = {}\n".format(self.ky_F)
        s += ".k.z_F  = {}\n".format(self.kz_F)
        s += ".k.x_dF  = {}\n".format(self.kx_dF)
        s += ".k.y_dF  = {}\n".format(self.ky_dF)
        s += ".k.z_dF  = {}\n".format(self.kz_dF)

        s += ".c.x_dep  = {}\n".format(self.cx_dep)
        s += ".c.y_dep  = {}\n".format(self.cy_dep)
        s += ".c.z_dep  = {}\n".format(self.cz_dep)
        s += ".c.x_F  = {}\n".format(self.cx_F)
        s += ".c.y_F  = {}\n".format(self.cy_F)
        s += ".c.z_F  = {}\n".format(self.cz_F)
        s += ".c.x_dF  = {}\n".format(self.cx_dF)
        s += ".c.y_dF  = {}\n".format(self.cy_dF)
        s += ".c.z_dF  = {}\n".format(self.cz_dF)
        return s


class BushingNL_F_1sFix(Interaction):
    def __init__(self, tag_S="tag_S1", tag_F="tag_F1", OP_R0=zer3, R_0L=I_3, k=Nul_k, c=Nul_c):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Position of ball center in the galilean frame
        self.OP_R0 = OP_R0
        self.R_0L  = R_0L
        # Parameters set by the ._build() method
        self.GP_Rs1  = []

        self.kx_dep = k['x_dep']
        self.kx_F   = k['x_F']
        self.kx_dF  = np.diff(k['x_F']) / np.diff(k['x_dep'])
        self.ky_dep = k['y_dep']
        self.ky_F   = k['y_F']
        self.ky_dF  = np.diff(k['y_F']) / np.diff(k['y_dep'])
        self.kz_dep = k['z_dep']
        self.kz_F   = k['z_F']
        self.kz_dF  = np.diff(k['z_F']) / np.diff(k['z_dep'])

        self.cx_dep = c['x_dep']
        self.cx_F   = c['x_F']
        self.cx_dF  = np.diff(c['x_F']) / np.diff(c['x_dep'])
        self.cy_dep = c['y_dep']
        self.cy_F   = c['y_F']
        self.cy_dF  = np.diff(c['x_F']) / np.diff(c['x_dep'])
        self.cz_dep = c['z_dep']
        self.cz_F   = c['z_F']
        self.cz_dF  = np.diff(c['x_F']) / np.diff(c['x_dep'])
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
        AB_L   = self.R_0L.T @ (position(q, GP_Rs1) - self.OP_R0)
        d_AB_L = self.R_0L.T @ velocity(q, dq, GP_Rs1)
        # Bushing force
        Force = np.zeros((3), dtype=y.dtype)
        Force[0] = interpol_aug(self.kx_dep, self.kx_F, AB_L[0]) + interpol_aug(self.cx_dep, self.cx_F, d_AB_L[0])
        Force[1] = interpol_aug(self.ky_dep, self.ky_F, AB_L[1]) + interpol_aug(self.cy_dep, self.cy_F, d_AB_L[1])
        Force[2] = interpol_aug(self.kz_dep, self.kz_F, AB_L[2]) + interpol_aug(self.cz_dep, self.cz_F, d_AB_L[2])
        F_bushing = -self.R_0L @ Force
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
        AB_L    = self.R_0L.T @ position(q, GP_Rs1) - self.OP_R0
        d_AB_L  = self.R_0L.T @ velocity(q, dq, GP_Rs1)

        d_AB_q  = self.R_0L.T @ transformation_v_3D(q, GP_Rs1)
        d_dAB_q = self.R_0L.T @ jac_transformation_a_3D(dq, GP_Rs1)

        # Bushing force
        Force = np.zeros((3))
        Force[0] = interpol_aug(self.kx_dep, self.kx_F, AB_L[0]) + interpol_aug(self.cx_dep, self.cx_F, d_AB_L[0])
        Force[1] = interpol_aug(self.ky_dep, self.ky_F, AB_L[1]) + interpol_aug(self.cy_dep, self.cy_F, d_AB_L[1])
        Force[2] = interpol_aug(self.kz_dep, self.kz_F, AB_L[2]) + interpol_aug(self.cz_dep, self.cz_F, d_AB_L[2])
        F_bushing = -self.R_0L @ Force

        draid = np.zeros((3))
        draid[0] = dico_seach_aug(self.kx_dep, self.kx_dF, AB_L[0])
        draid[1] = dico_seach_aug(self.ky_dep, self.ky_dF, AB_L[1])
        draid[2] = dico_seach_aug(self.kz_dep, self.kz_dF, AB_L[2])
        damor = np.zeros((3))
        damor[0] = dico_seach_aug(self.cx_dep, self.cx_dF, d_AB_L[0])
        damor[1] = dico_seach_aug(self.cy_dep, self.cy_dF, d_AB_L[1])
        damor[2] = dico_seach_aug(self.cz_dep, self.cz_dF, d_AB_L[2])

        d_F_q  = -self.R_0L @ (draid * d_AB_q.T + damor * d_dAB_q.T).T
        d_F_dq = -self.R_0L @ (damor * d_AB_q.T).T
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

        d_AB_q1  = -transformation_v_3D(q,  GP_Rs1)

        # Position and Velocity term d_AB
        AB_L   = self.R_0L.T @ (position(q, GP_Rs1) - self.OP_R0)
        d_AB_q  = self.R_0L.T @ transformation_v_3D(q, GP_Rs1)
        # Bushing force
        Force = np.zeros((3), dtype=y.dtype)
        Force[0] = interpol_aug(self.kx_dep, self.kx_F, AB_L[0])
        Force[1] = interpol_aug(self.ky_dep, self.ky_F, AB_L[1])
        Force[2] = interpol_aug(self.kz_dep, self.kz_F, AB_L[2])
        F_bushing = -self.R_0L @ Force
        
        draid = np.zeros((3))
        draid[0] = dico_seach_aug(self.kx_dep, self.kx_dF, AB_L[0])
        draid[1] = dico_seach_aug(self.ky_dep, self.ky_dF, AB_L[1])
        draid[2] = dico_seach_aug(self.kz_dep, self.kz_dF, AB_L[2])

        d_F_q1  = -self.R_0L @ (draid * d_AB_q.T).T
        # Virtual power
        P1 = virtual_power(F_bushing, zer3, q, GP_Rs1)

        P1_q1  = virtual_power( d_F_q1, zer37, q, GP_Rs1) \
            + jac_transformation_f_3D( F_bushing, zer3, GP_Rs1)

        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.A[np.ix_(ind_q1, ind_q1)]  += P1_q1
        return matrices

    def Newmark(self, t, y, lamb, matrices):
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = BushingNL_F_1sFix()
        i._copy(self)
        i.ind_c  = self.ind_c
        i.OP_R0  = self.OP_R0
        i.R_0L   = self.R_0L

        i.GP_Rs1  = self.GP_Rs1

        i.kx_dep = self.kx_dep.copy()
        i.ky_dep = self.ky_dep.copy()
        i.kz_dep = self.kz_dep.copy()
        i.kx_F   = self.kx_F.copy()
        i.ky_F   = self.ky_F.copy()
        i.kz_F   = self.kz_F.copy()
        i.kx_dF  = self.kx_dF.copy()
        i.ky_dF  = self.ky_dF.copy()
        i.kz_dF  = self.kz_dF.copy()

        i.cx_dep = self.cx_dep.copy()
        i.cy_dep = self.cy_dep.copy()
        i.cz_dep = self.cz_dep.copy()
        i.cx_F   = self.cx_F.copy()
        i.cy_F   = self.cy_F.copy()
        i.cz_F   = self.cz_F.copy()
        i.cx_dF  = self.cx_dF.copy()
        i.cy_dF  = self.cy_dF.copy()
        i.cz_dF  = self.cz_dF.copy()
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)
        s += ".OP_R0 \t = {}\n".format(self.OP_R0)
        s += ".R_0L  = {}\n".format(self.R_0L)

        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)

        s += ".k.x_dep  = {}\n".format(self.kx_dep)
        s += ".k.y_dep  = {}\n".format(self.ky_dep)
        s += ".k.z_dep  = {}\n".format(self.kz_dep)
        s += ".k.x_F  = {}\n".format(self.kx_F)
        s += ".k.y_F  = {}\n".format(self.ky_F)
        s += ".k.z_F  = {}\n".format(self.kz_F)
        s += ".k.x_dF  = {}\n".format(self.kx_dF)
        s += ".k.y_dF  = {}\n".format(self.ky_dF)
        s += ".k.z_dF  = {}\n".format(self.kz_dF)

        s += ".c.x_dep  = {}\n".format(self.cx_dep)
        s += ".c.y_dep  = {}\n".format(self.cy_dep)
        s += ".c.z_dep  = {}\n".format(self.cz_dep)
        s += ".c.x_F  = {}\n".format(self.cx_F)
        s += ".c.y_F  = {}\n".format(self.cy_F)
        s += ".c.z_F  = {}\n".format(self.cz_F)
        s += ".c.x_dF  = {}\n".format(self.cx_dF)
        s += ".c.y_dF  = {}\n".format(self.cy_dF)
        s += ".c.z_dF  = {}\n".format(self.cz_dF)
        return s


class BushingNL_M_1sFix(Interaction):
    def __init__(self, tag_S="tag_S1", tag_F="tag_F1", R_0L=I_3, k=Nul_k, c=Nul_c):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Parameters set by the ._build() method
        self.R_0L = R_0L
        self.q0L  = rotation_inv(R_0L)
        self.GP_Rs1 = []
        self.qs1l1  = []

        self.kx_dep = k['x_dep']
        self.kx_F   = k['x_F']
        self.kx_dF  = np.diff(k['x_F']) / np.diff(k['x_dep'])
        self.ky_dep = k['y_dep']
        self.ky_F   = k['y_F']
        self.ky_dF  = np.diff(k['y_F']) / np.diff(k['y_dep'])
        self.kz_dep = k['z_dep']
        self.kz_F   = k['z_F']
        self.kz_dF  = np.diff(k['z_F']) / np.diff(k['z_dep'])

        self.cx_dep = c['x_dep']
        self.cx_F   = c['x_F']
        self.cx_dF  = np.diff(c['x_F']) / np.diff(c['x_dep'])
        self.cy_dep = c['y_dep']
        self.cy_F   = c['y_F']
        self.cy_dF  = np.diff(c['y_F']) / np.diff(c['y_dep'])
        self.cz_dep = c['z_dep']
        self.cz_F   = c['z_F']
        self.cz_dF  = np.diff(c['z_F']) / np.diff(c['z_dep'])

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
        omega_12RL = 2 * self.R_0L.T @ E_quat_plus(q01) @ dq01
        # Bushing force
        Moment = np.zeros((3), dtype=y.dtype)
        Moment[0] = interpol_aug(self.kx_dep, self.kx_F, q0l1[0]) + interpol_aug(self.cx_dep, self.cx_F, omega_12RL[0])
        Moment[1] = interpol_aug(self.ky_dep, self.ky_F, q0l1[1]) + interpol_aug(self.cy_dep, self.cy_F, omega_12RL[1])
        Moment[2] = interpol_aug(self.kz_dep, self.kz_F, q0l1[2]) + interpol_aug(self.cz_dep, self.cz_F, omega_12RL[2])
        M_bushing = -self.R_0L @ Moment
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
        d_omega_12R0_q1  = -2 * self.R_0L.T @ E_quat_plus(dq01)
        d_omega_12R0_dq1 =  2 * self.R_0L.T @ E_quat_plus(q01)
        omega_12RL = d_omega_12R0_dq1 @ dq01


        # Bushing force
        Moment = np.zeros((3))
        Moment[0] = interpol_aug(self.kx_dep, self.kx_F, q0l1[0]) + interpol_aug(self.cx_dep, self.cx_F, omega_12RL[0])
        Moment[1] = interpol_aug(self.ky_dep, self.ky_F, q0l1[1]) + interpol_aug(self.cy_dep, self.cy_F, omega_12RL[1])
        Moment[2] = interpol_aug(self.kz_dep, self.kz_F, q0l1[2]) + interpol_aug(self.cz_dep, self.cz_F, omega_12RL[2])
        M_bushing = -self.R_0L @ Moment

        draid = np.zeros((3))
        draid[0] = dico_seach_aug(self.kx_dep, self.kx_dF, q0l1[0])
        draid[1] = dico_seach_aug(self.ky_dep, self.ky_dF, q0l1[1])
        draid[2] = dico_seach_aug(self.kz_dep, self.kz_dF, q0l1[2])
        damor = np.zeros((3))
        damor[0] = dico_seach_aug(self.cx_dep, self.cx_dF, omega_12RL[0])
        damor[1] = dico_seach_aug(self.cy_dep, self.cy_dF, omega_12RL[1])
        damor[2] = dico_seach_aug(self.cz_dep, self.cz_dF, omega_12RL[2])
        d_M_q1  = -self.R_0L @ (draid * d_q0l1_q1.T + damor * d_omega_12R0_q1.T).T
        d_M_dq1 = -self.R_0L @ (damor * d_omega_12R0_dq1.T).T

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
        Moment = np.zeros((3), dtype=y.dtype)
        Moment[0] = interpol_aug(self.kx_dep, self.kx_F, q0l1[0])
        Moment[1] = interpol_aug(self.ky_dep, self.ky_F, q0l1[1])
        Moment[2] = interpol_aug(self.kz_dep, self.kz_F, q0l1[2])
        M_bushing = -self.R_0L @ Moment
        M_bushing_loc = zer4.copy()
        M_bushing_loc[1:] = M_bushing

        draid = np.zeros((3))
        draid[0] = dico_seach_aug(self.kx_dep, self.kx_dF, q0l1[0])
        draid[1] = dico_seach_aug(self.ky_dep, self.ky_dF, q0l1[1])
        draid[2] = dico_seach_aug(self.kz_dep, self.kz_dF, q0l1[2])
        d_M_q1  = -self.R_0L @ (draid * d_q0l1_q1.T).T
        # Virtual power
        P1 = virtual_power(zer3,  M_bushing, q1, GP_Rs1)

        P1_q1  = jac_transformation_f_3D(zer3, M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q1, GP_Rs1)

        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.A[np.ix_(ind_q1, ind_q1)]  += P1_q1
        return matrices

    def Newmark(self, t, y, lamb, matrices):
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = BushingNL_M_1sFix()
        i._copy(self)
        i.ind_c  = self.ind_c

        i.R_0L   = self.R_0L
        i.q0L    = self.q0L
        i.GP_Rs1 = self.GP_Rs1
        i.qs1l1  = self.qs1l1

        i.kx_dep = self.kx_dep.copy()
        i.ky_dep = self.ky_dep.copy()
        i.kz_dep = self.kz_dep.copy()
        i.kx_F   = self.kx_F.copy()
        i.ky_F   = self.ky_F.copy()
        i.kz_F   = self.kz_F.copy()
        i.kx_dF  = self.kx_dF.copy()
        i.ky_dF  = self.ky_dF.copy()
        i.kz_dF  = self.kz_dF.copy()

        i.cx_dep = self.cx_dep.copy()
        i.cy_dep = self.cy_dep.copy()
        i.cz_dep = self.cz_dep.copy()
        i.cx_F   = self.cx_F.copy()
        i.cy_F   = self.cy_F.copy()
        i.cz_F   = self.cz_F.copy()
        i.cx_dF  = self.cx_dF.copy()
        i.cy_dF  = self.cy_dF.copy()
        i.cz_dF  = self.cz_dF.copy()
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)

        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".q0L  = {}\n".format(self.q0L)
        s += ".R_0L  = {}\n".format(self.R_0L)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)
        s += ".qs1l1  = {}\n".format(self.qs1l1)

        s += ".k.x_dep  = {}\n".format(self.kx_dep)
        s += ".k.y_dep  = {}\n".format(self.ky_dep)
        s += ".k.z_dep  = {}\n".format(self.kz_dep)
        s += ".k.x_F  = {}\n".format(self.kx_F)
        s += ".k.y_F  = {}\n".format(self.ky_F)
        s += ".k.z_F  = {}\n".format(self.kz_F)
        s += ".k.x_dF  = {}\n".format(self.kx_dF)
        s += ".k.y_dF  = {}\n".format(self.ky_dF)
        s += ".k.z_dF  = {}\n".format(self.kz_dF)

        s += ".c.x_dep  = {}\n".format(self.cx_dep)
        s += ".c.y_dep  = {}\n".format(self.cy_dep)
        s += ".c.z_dep  = {}\n".format(self.cz_dep)
        s += ".c.x_F  = {}\n".format(self.cx_F)
        s += ".c.y_F  = {}\n".format(self.cy_F)
        s += ".c.z_F  = {}\n".format(self.cz_F)
        s += ".c.x_dF  = {}\n".format(self.cx_dF)
        s += ".c.y_dF  = {}\n".format(self.cy_dF)
        s += ".c.z_dF  = {}\n".format(self.cz_dF)
        return s
