# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F.RENAUD and A.DEBARBOUILLE
"""

import numpy as np
from .._utils3D import I_3, zer3, zer34, zer37, MatConj, I_43_inf, \
    quat_product, E_quat_plus, E_quat_minus, quat_plus, quat_minus, quat_conjugate, \
    rotation, rotation_inv, projection_inv, position, velocity, khi_1, psi_v_3D, \
    jac_psi_a_3D, jac_psi_f_3D, virtual_power, interpol_aug, dico_search_aug
from .._interaction3D import Interaction

Nul_k = {'x_dep': np.array([-1, 1]), 'y_dep': np.array([-1, 1]), 'z_dep': np.array([-1, 1]), 'x_F': np.zeros((2)), 'y_F': np.zeros((2)), 'z_F': np.zeros((2))}
Nul_c = {'x_dep': np.array([-1, 1]), 'y_dep': np.array([-1, 1]), 'z_dep': np.array([-1, 1]), 'x_F': np.zeros((2)), 'y_F': np.zeros((2)), 'z_F': np.zeros((2))}


class BushingNL_F_2s(Interaction):
    """
    An interaction propagate forces between two solids.

    It's an interaction between frames of distinct bodies.
    If A is atached to the first body and B the second one.
    The dynamic produced is given by :
        f = R_0L1 ( k.AB_L1 + c.dAB_L1 )
    Where AB_L1 and dAB_L1 are the elongation vector and it derivation in local
    frame of body 1.
    R_0L1 is the rotation matrix between body frame 1 and reference frame.
    k and c are the constant behaviour laws (stiffness and damping).

    Attributes
    ----------
    label   : string
        Name given to the interaction instance.
    n_c     : int
        Number of constrans equations.
    ind_c   : np.array n_c x 1
        Indexes of this interaction in algebric system equation of multibody.
    tag_S   : list of strings
        Tag of all solid imply in this interaction.
    tag_F   : list of strings
        Tag of all frame imply in this interaction.
        The first frame is linked to the first solid, the second frame to the
        second solid, etc.
    ind_q1  : np.array 8 x 1
        Indexes position of first solid imply in diferential system equation of
        multibody.
    ind_dq1 : np.array 8 x 1
        Indexes velocity of first solid imply in diferential system equation of
        multibody.
    GP_Rs1  : np.array 3 x 1
        Local coordinate of frame of the first solid.
    R_1L    : np.array 3 x 3
        Rotation matrix between local body frame 1 and reference frame of
        body 1.
    ind_q2  : np.array 8 x 1
        Indexes position of second solid imply in diferential system equation
        of multibody.
    ind_dq2 : np.array 8 x 1
        Indexes velocity of second solid imply in diferential system equation
        of multibody.
    GP_Rs2  : np.array 3 x 1
        Local coordinate of frame of the second solid.
    kx_dep  : list of float
        Displacement values for the stiffness law in x direction.
    ky_dep  : list of float
        Displacement values for the stiffness law in y direction.
    kz_dep  : list of float
        Displacement values for the stiffness law in z direction.
    kx_F    : list of float
        Forces values for the stiffness law in z direction.
    ky_F    : list of float
        Forces values for the stiffness law in z direction.
    kz_F    : list of float
        Forces values for the stiffness law in z direction.
    cx_dep  : list of float
        Displacement values for the damping law in x direction.
    cy_dep  : list of float
        Displacement values for the damping law in y direction.
    cz_dep  : list of float
        Displacement values for the damping law in z direction.
    cx_F    : list of float
        Forces values for the damping law in z direction.
    cy_F    : list of float
        Forces values for the damping law in z direction.
    cz_F    : list of float
        Forces values for the damping law in z direction.
    """

    def __init__(self, tag_S=["tag_S1", "tag_S2"], tag_F=["tag_F1", "tag_F2"],
                 k=Nul_k, c=Nul_c):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Behaviour laws
        self.kx_dep = k['x_dep']
        self.kx_F   = k['x_F']
        self.ky_dep = k['y_dep']
        self.ky_F   = k['y_F']
        self.kz_dep = k['z_dep']
        self.kz_F   = k['z_F']

        self.cx_dep = c['x_dep']
        self.cx_F   = c['x_F']
        self.cy_dep = c['y_dep']
        self.cy_F   = c['y_F']
        self.cz_dep = c['z_dep']
        self.cz_F   = c['z_F']
        # Parameters set by the ._build() method
        self.GP_Rs1  = []
        self.R_1L    = []

        self.ind_q2  = []
        self.ind_dq2 = []
        self.GP_Rs2  = []

        self.ind_q1_q1 = []
        self.ind_q1_q2 = []
        self.ind_q2_q1 = []
        self.ind_q2_q2 = []

        self.kx_dF  = []
        self.ky_dF  = []
        self.kz_dF  = []

        self.cx_dF  = []
        self.cy_dF  = []
        self.cz_dF  = []

    def _build(self, solids, param, info):
        # Solid 1
        s1 = solids[self.tag_S[0]]
        f1 = s1.frames[self.tag_F[0]]
        self.GP_Rs1  = f1.position
        self.R_1L    = rotation(f1.p)
        # Solid 2
        s2 = solids[self.tag_S[1]]
        f2 = s2.frames[self.tag_F[1]]
        self.GP_Rs2  = f2.position
        # Indexes initialization
        self.ind_q1  = s1.ind_q
        self.ind_dq1 = s1.ind_dq
        self.ind_q2  = s2.ind_q
        self.ind_dq2 = s2.ind_dq
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])
        self.ind_q1_q2 = np.ix_(self.ind_q1[:7], self.ind_q2[:7])
        self.ind_q2_q1 = np.ix_(self.ind_q2[:7], self.ind_q1[:7])
        self.ind_q2_q2 = np.ix_(self.ind_q2[:7], self.ind_q2[:7])
        # Behaviour law
        self.kx_dF  = np.diff(self.kx_F) / np.diff(self.kx_dep)
        self.ky_dF  = np.diff(self.ky_F) / np.diff(self.ky_dep)
        self.kz_dF  = np.diff(self.kz_F) / np.diff(self.kz_dep)

        self.cx_dF  = np.diff(self.cx_F) / np.diff(self.cx_dep)
        self.cy_dF  = np.diff(self.cy_F) / np.diff(self.cy_dep)
        self.cz_dF  = np.diff(self.cz_F) / np.diff(self.cz_dep)

    def fun(self, t, y, matrices):
        """
        Terms from BushingNL_F_2s (dynamic) for ivp solver.

        Complete the term B,C and D of matrices to the multibody model.
        B for the dynamic term and C, D for kinematic.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector
        Parameters
        ----------
        t : float
            Time instant.
        y : np.array of 1 x dimension 8.Nomber_of_bodies
            State vector of the multibody model.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Solid 1
        q1     = y[ind_q1]
        dq1    = y[ind_dq1]
        p1    =  q1[3:]
        dp1   = dq1[3:]
        p1_et = quat_conjugate(p1)
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        R10    =     E_quat_plus(p1) @ E_quat_minus(p1).T
        dR10   = 2 * E_quat_plus(p1) @ E_quat_minus(dp1).T

        # Position and Velocity term d_AB
        GaB    = position(q2, GP_Rs2) - q1[:3]
        d_GaB  = velocity(q2, dq2, GP_Rs2) - dq1[:3]
        AB_L   = self.R_1L.T @ (0.5 * khi_1(p1_et, GaB) @ p1_et - GaB - GP_Rs1)
        d_AB_L = self.R_1L.T @ (khi_1(p1_et, GaB) @ MatConj @ dp1
                                + 0.5 * khi_1(p1_et, d_GaB) @ p1_et - d_GaB)
        # Bushing force
        Force     = np.zeros((3), dtype=y.dtype)
        Force[0]  = interpol_aug(self.kx_dep, self.kx_F, AB_L[0]) + interpol_aug(self.cx_dep, self.cx_F, d_AB_L[0])
        Force[1]  = interpol_aug(self.ky_dep, self.ky_F, AB_L[1]) + interpol_aug(self.cy_dep, self.cy_F, d_AB_L[1])
        Force[2]  = interpol_aug(self.kz_dep, self.kz_F, AB_L[2]) + interpol_aug(self.cz_dep, self.cz_F, d_AB_L[2])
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

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from BushingNL_F_2s (dynamic) for the ivp solver.

        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector

        Jacobians :
        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

        Parameters
        ----------
        t : float
            Time instant.
        y : np.array of 1 x (2.dimension 8.Nomber_of_bodies)
            State vector of the multibody model.
        d2q : np.array of 1 x dimension 8.Nomber_of_bodies
            Second derivation of position vector of the multibody model.
        lamb : np.array of dimension 1 x Nomber_of_constrains
            Lagrange Multiplier of constrains equations.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Solid 1
        q1     = y[ind_q1]
        p1    =  q1[3:]
        q1_et  = projection_inv(I_3) @ q1
        p1_et = q1_et[3:]

        dq1    = y[ind_dq1]
        dp1   = dq1[3:]
        dq1_et = projection_inv(I_3) @ dq1
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        R10    =     E_quat_plus(p1) @ E_quat_minus(p1).T
        R_0L1  = R10 @ self.R_1L
        dR10   = 2 * E_quat_plus(p1) @ E_quat_minus(dp1).T
        A      = R10 + (p1 @ p1 - 1) * I_3
        B      = dR10 + 2 * (p1 @ dp1) * I_3

        # Position and Velocity term d_AB
        GaB    = position(q2, GP_Rs2) - q1[:3]
        d_GaB  = velocity(q2, dq2, GP_Rs2) - dq1[:3]
        AB_L   = self.R_1L.T @ (0.5 * khi_1(p1_et, GaB) @ p1_et - GaB - GP_Rs1)
        d_AB_L = self.R_1L.T @ (khi_1(p1_et, GaB) @ MatConj @ dp1
                                + 0.5 * khi_1(p1_et, d_GaB) @ p1_et - d_GaB)

        d_AB_q1  = self.R_1L.T @ psi_v_3D(q1_et, GaB) @ projection_inv(-A)
        d_AB_q2  = self.R_1L.T @ A.T @ (psi_v_3D(q2,  GP_Rs2))
        d_dAB_q1 = self.R_1L.T @ (jac_psi_a_3D(dq1_et, GaB)
                                  + psi_v_3D(q1_et,  d_GaB)) @ projection_inv(-B)
        d_dAB_q2 = self.R_1L.T @ (A.T @ jac_psi_a_3D(dq2, GP_Rs2)
                                  + B.T @ psi_v_3D(q2, GP_Rs2))
        # Bushing force
        Force       = np.zeros((3))
        Force[0]    = interpol_aug(self.kx_dep, self.kx_F, AB_L[0]) + interpol_aug(self.cx_dep, self.cx_F, d_AB_L[0])
        Force[1]    = interpol_aug(self.ky_dep, self.ky_F, AB_L[1]) + interpol_aug(self.cy_dep, self.cy_F, d_AB_L[1])
        Force[2]    = interpol_aug(self.kz_dep, self.kz_F, AB_L[2]) + interpol_aug(self.cz_dep, self.cz_F, d_AB_L[2])
        F_bushing_1 = I_43_inf @ self.R_1L @ Force
        F_bushing   = R10 @ F_bushing_1[1:]

        draid    = np.zeros((3))
        draid[0] = dico_search_aug(self.kx_dep, self.kx_dF, AB_L[0])
        draid[1] = dico_search_aug(self.ky_dep, self.ky_dF, AB_L[1])
        draid[2] = dico_search_aug(self.kz_dep, self.kz_dF, AB_L[2])
        damor    = np.zeros((3))
        damor[0] = dico_search_aug(self.cx_dep, self.cx_dF, d_AB_L[0])
        damor[1] = dico_search_aug(self.cy_dep, self.cy_dF, d_AB_L[1])
        damor[2] = dico_search_aug(self.cz_dep, self.cz_dF, d_AB_L[2])

        d_F_q1  = R_0L1 @ (draid * d_AB_q1.T + damor * d_dAB_q1.T).T
        d_F_q1[:, 3:] += 2 * E_quat_plus(p1) @ quat_minus(F_bushing_1)
        d_F_q2  = R_0L1 @ (draid * d_AB_q2.T + damor * d_dAB_q2.T).T
        d_F_dq1 = R_0L1 @ (damor * d_AB_q1.T).T
        d_F_dq2 = R_0L1 @ (damor * d_AB_q2.T).T
        # Jacobian virtual power
        P1_q1  = virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + jac_psi_f_3D( F_bushing, zer3, GP_Rs1)
        P1_q2  = virtual_power( d_F_q2, zer37, q1, GP_Rs1)
        P2_q1  = virtual_power(-d_F_q1, zer37, q2, GP_Rs2)
        P2_q2  = virtual_power(-d_F_q2, zer37, q2, GP_Rs2) \
            + jac_psi_f_3D(-F_bushing, zer3, GP_Rs2)

        P1_dq1 = virtual_power( d_F_dq1, zer37, q1, GP_Rs1)
        P1_dq2 = virtual_power( d_F_dq2, zer37, q1, GP_Rs1)
        P2_dq1 = virtual_power(-d_F_dq1, zer37, q2, GP_Rs2)
        P2_dq2 = virtual_power(-d_F_dq2, zer37, q2, GP_Rs2)
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        matrices.jac_q[self.ind_q1_q2]  += P1_q2
        matrices.jac_q[self.ind_q2_q1]  += P2_q1
        matrices.jac_q[self.ind_q2_q2]  += P2_q2

        matrices.jac_dq[self.ind_q1_q1] += P1_dq1
        matrices.jac_dq[self.ind_q1_q2] += P1_dq2
        matrices.jac_dq[self.ind_q2_q1] += P2_dq1
        matrices.jac_dq[self.ind_q2_q2] += P2_dq2
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from BushingNL_F_2s (dynamic) for static solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector

        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

        Parameters
        ----------
        y : np.array of dimension 1 x 8.Nomber_of_bodies
            State vector of the multibody model.
        lamb : np.array of dimension 1 x Nomber_of_constrains
            Lagrange Multiplier of constrains equations.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
        # Indexes
        ind_q1 = self.ind_q1[:7]
        ind_q2 = self.ind_q2[:7]
        # Solid
        q1     = y[ind_q1]
        p1    =  q1[3:]
        q1_et  = projection_inv(I_3) @ q1
        p1_et = q1_et[3:]
        q2     = y[ind_q2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        R10    =     E_quat_plus(p1) @ E_quat_minus(p1).T
        R_0L1  = R10 @ self.R_1L
        A      = R10 + (p1 @ p1 - 1) * I_3

        # Position term d_AB
        GaB     = position(q2, GP_Rs2) - q1[:3]
        AB_L    = self.R_1L.T @ (0.5 * khi_1(p1_et, GaB) @ p1_et - GaB - GP_Rs1)
        d_AB_q1 = self.R_1L.T @ psi_v_3D(q1_et, GaB) @ projection_inv(-A)
        d_AB_q2 = self.R_1L.T @ A.T @ (psi_v_3D(q2,  GP_Rs2))

        # Bushing force
        Force       = np.zeros((3))
        Force[0]    = interpol_aug(self.kx_dep, self.kx_F, AB_L[0])
        Force[1]    = interpol_aug(self.ky_dep, self.ky_F, AB_L[1])
        Force[2]    = interpol_aug(self.kz_dep, self.kz_F, AB_L[2])
        F_bushing_1 = I_43_inf @ self.R_1L @ Force
        F_bushing   = R10 @ F_bushing_1[1:]

        draid    = np.zeros((3))
        draid[0] = dico_search_aug(self.kx_dep, self.kx_dF, AB_L[0])
        draid[1] = dico_search_aug(self.ky_dep, self.ky_dF, AB_L[1])
        draid[2] = dico_search_aug(self.kz_dep, self.kz_dF, AB_L[2])

        d_F_q1         = R_0L1 @ (draid * d_AB_q1.T).T
        d_F_q1[:, 3:] += 2 * E_quat_plus(p1) @ quat_minus(F_bushing_1)
        d_F_q2         = R_0L1 @ (draid * d_AB_q2.T).T
        # Virtual power
        P1 = virtual_power( F_bushing, zer3, q1, GP_Rs1)
        P2 = virtual_power(-F_bushing, zer3, q2, GP_Rs2)

        P1_q1  = virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + jac_psi_f_3D( F_bushing, zer3, GP_Rs1)
        P1_q2  = virtual_power( d_F_q2, zer37, q1, GP_Rs1)
        P2_q1  = virtual_power(-d_F_q1, zer37, q2, GP_Rs2)
        P2_q2  = virtual_power(-d_F_q2, zer37, q2, GP_Rs2) \
            + jac_psi_f_3D(-F_bushing, zer3, GP_Rs2)

        # Matrix assembly
        matrices.B[ind_q1]                += P1
        matrices.B[ind_q2]                += P2
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        matrices.jac_q[self.ind_q1_q2]  += P1_q2
        matrices.jac_q[self.ind_q2_q1]  += P2_q1
        matrices.jac_q[self.ind_q2_q2]  += P2_q2
        return matrices

    def newmark(self, t, y, lamb, matrices):                                    # Pas défini
        """
        Terms from BushingNL_F_2s (dynamic) for newmark solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector

        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

        Parameters
        ----------
        y : np.array of dimension 1 x 8.Nomber_of_bodies
            State vector of the multibody model.
        lamb : np.array of dimension 1 x Nomber_of_constrains
            Lagrange Multiplier of constrains equations.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Solid 1
        q1     = y[ind_q1]
        dq1    = y[ind_dq1]
        p1    =  q1[3:]
        dp1   = dq1[3:]
        q1_et  = projection_inv(I_3) @ q1
        p1_et = q1_et[3:]
        dq1_et = projection_inv(I_3) @ dq1
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        R10    =     E_quat_plus(p1) @ E_quat_minus(p1).T
        R_0L1  = R10 @ self.R_1L
        dR10   = 2 * E_quat_plus(p1) @ E_quat_minus(dp1).T
        A      = R10 + (p1 @ p1 - 1) * I_3
        B      = dR10 + 2 * (p1 @ dp1) * I_3

        # Position and Velocity term d_AB
        GaB    = position(q2, GP_Rs2) - q1[:3]
        d_GaB  = velocity(q2, dq2, GP_Rs2) - dq1[:3]
        AB_L   = self.R_1L.T @ (0.5 * khi_1(p1_et, GaB) @ p1_et - GaB - GP_Rs1)
        d_AB_L = self.R_1L.T @ (khi_1(p1_et, GaB) @ MatConj @ dp1
                                + 0.5 * khi_1(p1_et, d_GaB) @ p1_et - d_GaB)
        # Jacobian of elongation and derivation
        d_AB_q1  = self.R_1L.T @ psi_v_3D(q1_et, GaB) @ projection_inv(-A)
        d_AB_q2  = self.R_1L.T @ A.T @ (psi_v_3D(q2,  GP_Rs2))
        d_dAB_q1 = self.R_1L.T @ (jac_psi_a_3D(dq1_et, GaB)
                                  + psi_v_3D(q1_et,  d_GaB)) @ projection_inv(-B)
        d_dAB_q2 = self.R_1L.T @ (A.T @ jac_psi_a_3D(dq2, GP_Rs2)
                                  + B.T @ psi_v_3D(q2, GP_Rs2))
        # Bushing force
        Force       = np.zeros((3))
        Force[0]    = interpol_aug(self.kx_dep, self.kx_F, AB_L[0]) + interpol_aug(self.cx_dep, self.cx_F, d_AB_L[0])
        Force[1]    = interpol_aug(self.ky_dep, self.ky_F, AB_L[1]) + interpol_aug(self.cy_dep, self.cy_F, d_AB_L[1])
        Force[2]    = interpol_aug(self.kz_dep, self.kz_F, AB_L[2]) + interpol_aug(self.cz_dep, self.cz_F, d_AB_L[2])
        F_bushing_1 = I_43_inf @ self.R_1L @ Force
        F_bushing   = R10 @ F_bushing_1[1:]
        # Jacobian of bushing forces
        draid    = np.zeros((3))
        draid[0] = dico_search_aug(self.kx_dep, self.kx_dF, AB_L[0])
        draid[1] = dico_search_aug(self.ky_dep, self.ky_dF, AB_L[1])
        draid[2] = dico_search_aug(self.kz_dep, self.kz_dF, AB_L[2])
        damor    = np.zeros((3))
        damor[0] = dico_search_aug(self.cx_dep, self.cx_dF, d_AB_L[0])
        damor[1] = dico_search_aug(self.cy_dep, self.cy_dF, d_AB_L[1])
        damor[2] = dico_search_aug(self.cz_dep, self.cz_dF, d_AB_L[2])

        d_F_q1  = R_0L1 @ (draid * d_AB_q1.T + damor * d_dAB_q1.T).T
        d_F_q1[:, 3:] += 2 * E_quat_plus(p1) @ quat_minus(F_bushing_1)
        d_F_q2  = R_0L1 @ (draid * d_AB_q2.T + damor * d_dAB_q2.T).T
        d_F_dq1 = R_0L1 @ (damor * d_AB_q1.T).T
        d_F_dq2 = R_0L1 @ (damor * d_AB_q2.T).T
        # Virtual power
        P1 = virtual_power( F_bushing, zer3, q1, GP_Rs1)
        P2 = virtual_power(-F_bushing, zer3, q2, GP_Rs2)
        # Jacobian virtual power
        P1_q1  = virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + jac_psi_f_3D( F_bushing, zer3, GP_Rs1)
        P1_q2  = virtual_power( d_F_q2, zer37, q1, GP_Rs1)
        P2_q1  = virtual_power(-d_F_q1, zer37, q2, GP_Rs2)
        P2_q2  = virtual_power(-d_F_q2, zer37, q2, GP_Rs2) \
            + jac_psi_f_3D(-F_bushing, zer3, GP_Rs2)

        P1_dq1 = virtual_power( d_F_dq1, zer37, q1, GP_Rs1)
        P1_dq2 = virtual_power( d_F_dq2, zer37, q1, GP_Rs1)
        P2_dq1 = virtual_power(-d_F_dq1, zer37, q2, GP_Rs2)
        P2_dq2 = virtual_power(-d_F_dq2, zer37, q2, GP_Rs2)
        # Matrix assembly
        matrices.B[ind_q1]                += P1
        matrices.B[ind_q2]                += P2

        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        matrices.jac_q[self.ind_q1_q2]  += P1_q2
        matrices.jac_q[self.ind_q2_q1]  += P2_q1
        matrices.jac_q[self.ind_q2_q2]  += P2_q2

        matrices.jac_dq[self.ind_q1_q1] += P1_dq1
        matrices.jac_dq[self.ind_q1_q2] += P1_dq2
        matrices.jac_dq[self.ind_q2_q1] += P2_dq1
        matrices.jac_dq[self.ind_q2_q2] += P2_dq2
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

        i.kx_dep  = self.kx_dep.copy()
        i.ky_dep  = self.ky_dep.copy()
        i.kz_dep  = self.kz_dep.copy()
        i.kx_F    = self.kx_F.copy()
        i.ky_F    = self.ky_F.copy()
        i.kz_F    = self.kz_F.copy()
        i.kx_dF   = self.kx_dF.copy()
        i.ky_dF   = self.ky_dF.copy()
        i.kz_dF   = self.kz_dF.copy()

        i.cx_dep  = self.cx_dep.copy()
        i.cy_dep  = self.cy_dep.copy()
        i.cz_dep  = self.cz_dep.copy()
        i.cx_F    = self.cx_F.copy()
        i.cy_F    = self.cy_F.copy()
        i.cz_F    = self.cz_F.copy()
        i.cx_dF   = self.cx_dF.copy()
        i.cy_dF   = self.cy_dF.copy()
        i.cz_dF   = self.cz_dF.copy()

        i.ind_q1_q1 = self.ind_q1_q1
        i.ind_q1_q2 = self.ind_q1_q2
        i.ind_q2_q1 = self.ind_q2_q1
        i.ind_q2_q2 = self.ind_q2_q2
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

        s += ".c.ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        s += ".c.ind_q1_q2  = {}\n".format(self.ind_q1_q2)
        s += ".c.ind_q2_q1  = {}\n".format(self.ind_q2_q1)
        s += ".c.ind_q2_q2  = {}\n".format(self.ind_q2_q2)
        return s


class BushingNL_M_2s(Interaction):
    """
    An interaction propagate tork between two solids.

    It's an interaction between frames of distinct bodies.
    If A is atached to the first body and B the second one.
    The dynamic produced is given by :
        f = R_0L1 ( k.pv_0L1 + c.w_0L1 )
    Where pv_0L1 and w_0L1 are the quaternion of the rotation between both
    frames and rotation rate given in local frame of body 1.
    R_0L1 is the rotation matrix between body frame 1 and reference frame.
    k and c are the constant behaviour laws (stiffness and damping).

    Attributes
    ----------
    label : string
        Name given to the interaction instance.
    n_c     : int
        Number of constrans equations.
    ind_c   : np.array n_c x 1
        Indexes of this interaction in algebric system equation of multibody.
    tag_S   : list of strings
        Tag of all solid imply in this interaction.
    tag_F   : list of strings
        Tag of all frame imply in this interaction.
        The first frame is linked to the first solid, the second frame to the
        second solid, etc.
    ind_q1  : np.array 8 x 1
        Indexes position of first solid imply in diferential system equation of
        multibody.
    ind_dq1 : np.array 8 x 1
        Indexes velocity of first solid imply in diferential system equation of
        multibody.
    GP_Rs1  : np.array 3 x 1
        Local coordinate of frame of the first solid.
    qs1l1   : np.array 4 x 1
        Quaternion for the local rotation of the frame of the body and the
        reference frame of the body 1.
    ind_q2  : np.array 8 x 1
        Indexes position of second solid imply in diferential system equation
        of multibody.
    ind_dq2 : np.array 8 x 1
        Indexes velocity of second solid imply in diferential system equation
        of multibody.
    GP_Rs2  : np.array 3 x 1
        Local coordinate of frame of the second solid.
    qs2l2   : np.array 4 x 1
        Quaternion for the local rotation of the frame of the body and the
        reference frame of the body 2.
    kx_dep  : list of float
        Displacement values for the stiffness law in x direction.
    ky_dep  : list of float
        Displacement values for the stiffness law in y direction.
    kz_dep  : list of float
        Displacement values for the stiffness law in z direction.
    kx_F    : list of float
        Tork values for the stiffness law in z direction.
    ky_F    : list of float
        Tork values for the stiffness law in z direction.
    kz_F    : list of float
        Tork values for the stiffness law in z direction.
    cx_dep  : list of float
        Displacement values for the damping law in x direction.
    cy_dep  : list of float
        Displacement values for the damping law in y direction.
    cz_dep  : list of float
        Displacement values for the damping law in z direction.
    cx_F    : list of float
        Tork values for the damping law in z direction.
    cy_F    : list of float
        Tork values for the damping law in z direction.
    cz_F    : list of float
        Tork values for the damping law in z direction.
    """

    def __init__(self, tag_S=["tag_S1", "tag_S2"], tag_F=["tag_F1", "tag_F2"],
                 k=Nul_k, c=Nul_k):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Behaviour laws
        self.kx_dep = k['x_dep']
        self.kx_F   = k['x_F']
        self.ky_dep = k['y_dep']
        self.ky_F   = k['y_F']
        self.kz_dep = k['z_dep']
        self.kz_F   = k['z_F']

        self.cx_dep = c['x_dep']
        self.cx_F   = c['x_F']
        self.cy_dep = c['y_dep']
        self.cy_F   = c['y_F']
        self.cz_dep = c['z_dep']
        self.cz_F   = c['z_F']
        # Parameters set by the ._build() method
        self.GP_Rs1  = []
        self.qs1l1   = []

        self.ind_q2  = []
        self.ind_dq2 = []
        self.GP_Rs2  = []
        self.qs2l2   = []

        self.ind_q1_q1 = []
        self.ind_q1_p1 = []
        self.ind_q1_p2 = []
        self.ind_q2_p1 = []
        self.ind_q2_q2 = []
        self.ind_q2_p2 = []

        self.kx_dF  = []
        self.ky_dF  = []
        self.kz_dF  = []

        self.cx_dF  = []
        self.cy_dF  = []
        self.cz_dF  = []

    def _build(self, solids, param, info):
        # Solid 1
        s1 = solids[self.tag_S[0]]
        f1 = s1.frames[self.tag_F[0]]
        self.qs1l1   = f1.p
        self.GP_Rs1  = f1.position
        # Solid 2
        s2 = solids[self.tag_S[1]]
        f2 = s2.frames[self.tag_F[1]]
        self.qs2l2   = f2.p
        self.GP_Rs2  = f2.position
        # Indexes initialization
        self.ind_q1  = s1.ind_q
        self.ind_dq1 = s1.ind_dq
        self.ind_q2  = s2.ind_q
        self.ind_dq2 = s2.ind_dq
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])
        self.ind_q1_p1 = np.ix_(self.ind_q1[:7], self.ind_q1[3:7])
        self.ind_q1_p2 = np.ix_(self.ind_q1[:7], self.ind_q2[3:7])
        self.ind_q2_p1 = np.ix_(self.ind_q2[:7], self.ind_q1[3:7])
        self.ind_q2_q2 = np.ix_(self.ind_q2[:7], self.ind_q2[:7])
        self.ind_q2_p2 = np.ix_(self.ind_q2[:7], self.ind_q2[3:7])
        # Behaviour law
        self.kx_dF  = np.diff(self.kx_F) / np.diff(self.kx_dep)
        self.ky_dF  = np.diff(self.ky_F) / np.diff(self.ky_dep)
        self.kz_dF  = np.diff(self.kz_F) / np.diff(self.kz_dep)

        self.cx_dF  = np.diff(self.cx_F) / np.diff(self.cx_dep)
        self.cy_dF  = np.diff(self.cy_F) / np.diff(self.cy_dep)
        self.cz_dF  = np.diff(self.cz_F) / np.diff(self.cz_dep)

    def fun(self, t, y, matrices):
        """
        Terms from BushingNL_M_2s (dynamic) for ivp solver.

        Complete the term B,C and D of matrices to the multibody model.
        B for the dynamic term and C, D for kinematic.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector
        Parameters
        ----------
        t : float
            Time instant.
        y : np.array of 1 x dimension 8.Nomber_of_bodies
            State vector of the multibody model.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Solid 1
        q1   = y[ind_q1]
        dq1  = y[ind_dq1]
        p1  =  q1[3:]
        dp1 = dq1[3:]
        # Solid 2
        q2   = y[ind_q2]
        dq2  = y[ind_dq2]
        p2  =  q2[3:]
        dp2 = dq2[3:]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Quaternion
        q0l2    = quat_product(p2, self.qs2l2)
        q0l1    = quat_product(p1, self.qs1l1)
        R_0L1   = E_quat_plus(q0l1) @ E_quat_minus(q0l1).T
        ql1l2_L = R_0L1.T @ E_quat_minus(q0l1) @ q0l2

        # angular speed
        omega_12RL = 2 * R_0L1.T @ (E_quat_plus(p2) @ dp2 - E_quat_plus(p1) @ dp1)
        # Bushing force
        Moment    = np.zeros((3), dtype=y.dtype)
        Moment[0] = interpol_aug(self.kx_dep, self.kx_F, ql1l2_L[0]) + interpol_aug(self.cx_dep, self.cx_F, omega_12RL[0])
        Moment[1] = interpol_aug(self.ky_dep, self.ky_F, ql1l2_L[1]) + interpol_aug(self.cy_dep, self.cy_F, omega_12RL[1])
        Moment[2] = interpol_aug(self.kz_dep, self.kz_F, ql1l2_L[2]) + interpol_aug(self.cz_dep, self.cz_F, omega_12RL[2])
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

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from BushingNL_M_2s (dynamic) for the ivp solver.

        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector

        Jacobians :
        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

        Parameters
        ----------
        t : float
            Time instant.
        y : np.array of 1 x (2.dimension 8.Nomber_of_bodies)
            State vector of the multibody model.
        d2q : np.array of 1 x dimension 8.Nomber_of_bodies
            Second derivation of position vector of the multibody model.
        lamb : np.array of dimension 1 x Nomber_of_constrains
            Lagrange Multiplier of constrains equations.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Solid 1
        q1   = y[ind_q1]
        dq1  = y[ind_dq1]
        p1  =  q1[3:]
        dp1 = dq1[3:]
        R10  = self.rotation(p1)
        # Solid 2
        q2   = y[ind_q2]
        dq2  = y[ind_dq2]
        p2  =  q2[3:]
        dp2 = dq2[3:]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Quaternion
        q0l2       = quat_product(p2, self.qs2l2)
        q0l1       = quat_product(p1, self.qs1l1)
        R_0L1      = E_quat_plus(q0l1) @ E_quat_minus(q0l1).T
        ql1l2_0    = quat_product(quat_conjugate(q0l1), q0l2)
        ql1l2_0[0] = 0
        ql1l2_L    =  R_0L1.T @ ql1l2_0[1:]
        d_ql1l2_q1 = -R_0L1.T @ E_quat_minus(q0l2) @ quat_minus( self.qs1l1) + \
                      2 * E_quat_minus(q0l1) @ quat_plus(ql1l2_0) @ quat_minus(self.qs1l1)
        d_ql1l2_q2 =  R_0L1.T @ E_quat_minus(q0l1) @ quat_minus(self.qs2l2)

        # Angular speed
        omega_12R0 = 2 * I_43_inf @ (E_quat_plus(p2) @ dp2 - E_quat_plus(p1) @ dp1)
        omega_12RL = R_0L1.T @ omega_12R0[1:]

        d_omega_12RL_q1  =  2 * R_0L1.T @ E_quat_plus(dp1) + 2 * E_quat_minus(q0l1) @ quat_plus(omega_12R0) @ quat_minus(self.qs1l1)
        d_omega_12RL_q2  = -2 * R_0L1.T @ E_quat_plus(dp2)
        d_omega_12RL_dq1 = -2 * R_0L1.T @ E_quat_plus(p1)
        d_omega_12RL_dq2 =  2 * R_0L1.T @ E_quat_plus(p2)
        # Bushing force
        Moment    = np.zeros((4))
        Moment[1] = interpol_aug(self.kx_dep, self.kx_F, ql1l2_L[0]) + interpol_aug(self.cx_dep, self.cx_F, omega_12RL[0])
        Moment[2] = interpol_aug(self.ky_dep, self.ky_F, ql1l2_L[1]) + interpol_aug(self.cy_dep, self.cy_F, omega_12RL[1])
        Moment[3] = interpol_aug(self.kz_dep, self.kz_F, ql1l2_L[2]) + interpol_aug(self.cz_dep, self.cz_F, omega_12RL[2])
        M_bushing = R_0L1 @ Moment[1:]

        draid    = np.zeros((3))
        draid[0] = dico_search_aug(self.kx_dep, self.kx_dF, ql1l2_L[0])
        draid[1] = dico_search_aug(self.ky_dep, self.ky_dF, ql1l2_L[1])
        draid[2] = dico_search_aug(self.kz_dep, self.kz_dF, ql1l2_L[2])
        damor    = np.zeros((3))
        damor[0] = dico_search_aug(self.cx_dep, self.cx_dF, omega_12RL[0])
        damor[1] = dico_search_aug(self.cy_dep, self.cy_dF, omega_12RL[1])
        damor[2] = dico_search_aug(self.cz_dep, self.cz_dF, omega_12RL[2])

        d_M_q1  = R_0L1 @ (draid * d_ql1l2_q1.T + damor * d_omega_12RL_q1.T).T \
                + 2 * E_quat_plus(q0l1) @ quat_minus(Moment) @ quat_minus(self.qs1l1)
        d_M_q2  = R_0L1 @ (draid * d_ql1l2_q2.T + damor * d_omega_12RL_q2.T).T
        d_M_dq1 = R_0L1 @ (damor * d_omega_12RL_dq1.T).T
        d_M_dq2 = R_0L1 @ (damor * d_omega_12RL_dq2.T).T

        # Jacobian virtual power
        P1_q1  = jac_psi_f_3D(zer3,  M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q1, GP_Rs1)
        P1_q2  = virtual_power(zer34,  d_M_q2, q1, GP_Rs1)
        P2_q1  = virtual_power(zer34, -d_M_q1, q2, GP_Rs2)
        P2_q2  = jac_psi_f_3D(zer3, -M_bushing, GP_Rs2)
        P2_q2[:, 3:] += virtual_power(zer34, -d_M_q2, q2, GP_Rs2)

        P1_dq1 = virtual_power(zer34,  d_M_dq1, q1, GP_Rs1)
        P1_dq2 = virtual_power(zer34,  d_M_dq2, q1, GP_Rs1)
        P2_dq1 = virtual_power(zer34, -d_M_dq1, q2, GP_Rs2)
        P2_dq2 = virtual_power(zer34, -d_M_dq2, q2, GP_Rs2)
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        matrices.jac_q[self.ind_q1_p2]  += P1_q2
        matrices.jac_q[self.ind_q2_p1]  += P2_q1
        matrices.jac_q[self.ind_q2_q2]  += P2_q2

        matrices.jac_dq[self.ind_q1_p1] += P1_dq1
        matrices.jac_dq[self.ind_q1_p2] += P1_dq2
        matrices.jac_dq[self.ind_q2_p1] += P2_dq1
        matrices.jac_dq[self.ind_q2_p2] += P2_dq2
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from BushingNL_M_2s (dynamic) for static solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector

        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

        Parameters
        ----------
        y : np.array of dimension 1 x 8.Nomber_of_bodies
            State vector of the multibody model.
        lamb : np.array of dimension 1 x Nomber_of_constrains
            Lagrange Multiplier of constrains equations.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        # Solid 
        q1  = y[ind_q1]
        q2  = y[ind_q2]
        p1 = q1[3:]
        p2 = q2[3:]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Quaternion
        q0l2       = quat_product(p2, self.qs2l2)
        q0l1       = quat_product(p1, self.qs1l1)
        R_0L1      = E_quat_plus(q0l1) @ E_quat_minus(q0l1).T
        ql1l2_0    =  quat_product(quat_conjugate(q0l1), q0l2)
        ql1l2_0[0] = 0
        ql1l2_L    =  R_0L1.T @ ql1l2_0[1:]
        d_ql1l2_q1 = -R_0L1.T @ E_quat_minus(q0l2) @ quat_minus( self.qs1l1) + \
                      2 * E_quat_minus(q0l1) @ quat_plus(ql1l2_0) @ quat_minus(self.qs1l1)
        d_ql1l2_q2 =  R_0L1.T @ E_quat_minus(q0l1) @ quat_minus(self.qs2l2)

        # Bushing force
        Moment        = np.zeros((4), dtype=y.dtype)
        Moment[1]     = interpol_aug(self.kx_dep, self.kx_F, ql1l2_L[0])
        Moment[2]     = interpol_aug(self.ky_dep, self.ky_F, ql1l2_L[1])
        Moment[3]     = interpol_aug(self.kz_dep, self.kz_F, ql1l2_L[2])
        M_bushing     = R_0L1 @ Moment[1:]

        draid    = np.zeros((3))
        draid[0] = dico_search_aug(self.kx_dep, self.kx_dF, ql1l2_L[0])
        draid[1] = dico_search_aug(self.ky_dep, self.ky_dF, ql1l2_L[1])
        draid[2] = dico_search_aug(self.kz_dep, self.kz_dF, ql1l2_L[2])

        d_M_q1 = R_0L1 @ (draid * d_ql1l2_q1.T).T \
                + 2 * E_quat_plus(q0l1) @ quat_minus(Moment) @ quat_minus(self.qs1l1)
        d_M_q2 = R_0L1 @ (draid * d_ql1l2_q2.T).T

        # Virtual power
        P1 = virtual_power(zer3,  M_bushing, q1, GP_Rs1)
        P2 = virtual_power(zer3, -M_bushing, q2, GP_Rs2)

        P1_q1         = jac_psi_f_3D(zer3,  M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q1, GP_Rs1)
        P1_q2         = virtual_power(zer34,  d_M_q2, q1, GP_Rs1)
        P2_q1         = virtual_power(zer34, -d_M_q1, q2, GP_Rs2)
        P2_q2         = jac_psi_f_3D(zer3, -M_bushing, GP_Rs2)
        P2_q2[:, 3:] += virtual_power(zer34, -d_M_q2, q2, GP_Rs2)

        # Matrix assembly
        matrices.B[ind_q1]               += P1
        matrices.B[ind_q2]               += P2
        matrices.jac_q[self.ind_q1_q1] += P1_q1
        matrices.jac_q[self.ind_q1_p2] += P1_q2
        matrices.jac_q[self.ind_q2_p1] += P2_q1
        matrices.jac_q[self.ind_q2_q2] += P2_q2
        return matrices

    def newmark(self, t, y, lamb, matrices):                                    # Pas défini
        """
        Terms from BushingNL_M_2s (dynamic) for newmark solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector

        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

        Parameters
        ----------
        y : np.array of dimension 1 x 8.Nomber_of_bodies
            State vector of the multibody model.
        lamb : np.array of dimension 1 x Nomber_of_constrains
            Lagrange Multiplier of constrains equations.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Solid 1
        q1   = y[ind_q1]
        dq1  = y[ind_dq1]
        p1  =  q1[3:]
        dp1 = dq1[3:]
        # Solid 2
        q2   = y[ind_q2]
        dq2  = y[ind_dq2]
        p2  =  q2[3:]
        dp2 = dq2[3:]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Quaternion
        q0l2    = quat_product(p2, self.qs2l2)
        q0l1    = quat_product(p1, self.qs1l1)
        R10     = rotation(p1)
        R_0L1   = E_quat_plus(q0l1) @ E_quat_minus(q0l1).T
        ql1l2_0    = quat_product(quat_conjugate(q0l1), q0l2)
        ql1l2_0[0] = 0
        ql1l2_L    =  R_0L1.T @ ql1l2_0[1:]
        d_ql1l2_q1 = -R_0L1.T @ E_quat_minus(q0l2) @ quat_minus( self.qs1l1) + \
                      2 * E_quat_minus(q0l1) @ quat_plus(ql1l2_0) @ quat_minus(self.qs1l1)
        d_ql1l2_q2 =  R_0L1.T @ E_quat_minus(q0l1) @ quat_minus(self.qs2l2)

        # angular speed
        omega_12R0 = 2 * I_43_inf @ (E_quat_plus(p2) @ dp2 - E_quat_plus(p1) @ dp1)
        omega_12RL = R_0L1.T @ omega_12R0[1:]
        # Jacobian of rotation rate
        d_omega_12RL_q1  =  2 * R_0L1.T @ E_quat_plus(dp1) + 2 * E_quat_minus(q0l1) @ quat_plus(omega_12R0) @ quat_minus(self.qs1l1)
        d_omega_12RL_q2  = -2 * R_0L1.T @ E_quat_plus(dp2)
        d_omega_12RL_dq1 = -2 * R_0L1.T @ E_quat_plus(p1)
        d_omega_12RL_dq2 =  2 * R_0L1.T @ E_quat_plus(p2)
        # Bushing force
        Moment    = np.zeros((4))
        Moment[1] = interpol_aug(self.kx_dep, self.kx_F, ql1l2_L[0]) + interpol_aug(self.cx_dep, self.cx_F, omega_12RL[0])
        Moment[2] = interpol_aug(self.ky_dep, self.ky_F, ql1l2_L[1]) + interpol_aug(self.cy_dep, self.cy_F, omega_12RL[1])
        Moment[3] = interpol_aug(self.kz_dep, self.kz_F, ql1l2_L[2]) + interpol_aug(self.cz_dep, self.cz_F, omega_12RL[2])
        M_bushing = R_0L1 @ Moment[1:]
        # Jacobian of bushing tork
        draid    = np.zeros((3))
        draid[0] = dico_search_aug(self.kx_dep, self.kx_dF, ql1l2_L[0])
        draid[1] = dico_search_aug(self.ky_dep, self.ky_dF, ql1l2_L[1])
        draid[2] = dico_search_aug(self.kz_dep, self.kz_dF, ql1l2_L[2])
        damor    = np.zeros((3))
        damor[0] = dico_search_aug(self.cx_dep, self.cx_dF, omega_12RL[0])
        damor[1] = dico_search_aug(self.cy_dep, self.cy_dF, omega_12RL[1])
        damor[2] = dico_search_aug(self.cz_dep, self.cz_dF, omega_12RL[2])

        d_M_q1  = R_0L1 @ (draid * d_ql1l2_q1.T + damor * d_omega_12RL_q1.T).T \
                + 2 * E_quat_plus(q0l1) @ quat_minus(Moment) @ quat_minus(self.qs1l1)
        d_M_q2  = R_0L1 @ (draid * d_ql1l2_q2.T + damor * d_omega_12RL_q2.T).T
        d_M_dq1 = R_0L1 @ (damor * d_omega_12RL_dq1.T).T
        d_M_dq2 = R_0L1 @ (damor * d_omega_12RL_dq2.T).T
        # Virtual power
        P1 = virtual_power(zer3,  M_bushing, q1, GP_Rs1)
        P2 = virtual_power(zer3, -M_bushing, q2, GP_Rs2)
        # Jacobian virtual power
        P1_q1  = jac_psi_f_3D(zer3,  M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q1, GP_Rs1)
        P1_q2  = virtual_power(zer34,  d_M_q2, q1, GP_Rs1)
        P2_q1  = virtual_power(zer34, -d_M_q1, q2, GP_Rs2)
        P2_q2  = jac_psi_f_3D(zer3, -M_bushing, GP_Rs2)
        P2_q2[:, 3:] += virtual_power(zer34, -d_M_q2, q2, GP_Rs2)

        P1_dq1 = virtual_power(zer34,  d_M_dq1, q1, GP_Rs1)
        P1_dq2 = virtual_power(zer34,  d_M_dq2, q1, GP_Rs1)
        P2_dq1 = virtual_power(zer34, -d_M_dq1, q2, GP_Rs2)
        P2_dq2 = virtual_power(zer34, -d_M_dq2, q2, GP_Rs2)
        # Matrix assembly
        matrices.B[ind_q1]                += P1
        matrices.B[ind_q2]                += P2

        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        matrices.jac_q[self.ind_q1_p2]  += P1_q2
        matrices.jac_q[self.ind_q2_p1]  += P2_q1
        matrices.jac_q[self.ind_q2_q2]  += P2_q2

        matrices.jac_dq[self.ind_q1_p1] += P1_dq1
        matrices.jac_dq[self.ind_q1_p2] += P1_dq2
        matrices.jac_dq[self.ind_q2_p1] += P2_dq1
        matrices.jac_dq[self.ind_q2_p2] += P2_dq2
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = BushingNL_M_2s()
        i._copy(self)
        i.ind_c   = self.ind_c

        i.GP_Rs1  = self.GP_Rs1
        i.qs1l1   = self.qs1l1

        i.ind_q2  = self.ind_q2
        i.ind_dq2 = self.ind_dq2
        i.GP_Rs2  = self.GP_Rs2
        i.qs2l2   = self.qs2l2

        i.kx_dep  = self.kx_dep.copy()
        i.ky_dep  = self.ky_dep.copy()
        i.kz_dep  = self.kz_dep.copy()
        i.kx_F    = self.kx_F.copy()
        i.ky_F    = self.ky_F.copy()
        i.kz_F    = self.kz_F.copy()
        i.kx_dF   = self.kx_dF.copy()
        i.ky_dF   = self.ky_dF.copy()
        i.kz_dF   = self.kz_dF.copy()

        i.cx_dep  = self.cx_dep.copy()
        i.cy_dep  = self.cy_dep.copy()
        i.cz_dep  = self.cz_dep.copy()
        i.cx_F    = self.cx_F.copy()
        i.cy_F    = self.cy_F.copy()
        i.cz_F    = self.cz_F.copy()
        i.cx_dF   = self.cx_dF.copy()
        i.cy_dF   = self.cy_dF.copy()
        i.cz_dF   = self.cz_dF.copy()

        i.ind_q1_q1 = self.ind_q1_q1
        i.ind_q1_p1 = self.ind_q1_p1
        i.ind_q1_p2 = self.ind_q1_p2
        i.ind_q2_p1 = self.ind_q2_p1
        i.ind_q2_q2 = self.ind_q2_q2
        i.ind_q2_p2 = self.ind_q2_p2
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

        s += ".c.ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        s += ".c.ind_q1_p1  = {}\n".format(self.ind_q1_p1)
        s += ".c.ind_q1_p2  = {}\n".format(self.ind_q1_p2)
        s += ".c.ind_q2_p1  = {}\n".format(self.ind_q2_p1)
        s += ".c.ind_q2_q2  = {}\n".format(self.ind_q2_q2)
        s += ".c.ind_q2_p2  = {}\n".format(self.ind_q2_p2)
        return s


class BushingNL_F_1sFix(Interaction):
    """
    An interaction propagate forces between two solids.

    It's an interaction between a frame of a body and a frame fixed.
    If A is atached to the body and B the center of the fixed frame.
    The dynamic produced is given by :
        f = R_0L1 ( k.AB_L + c.dAB_L )
    where AB_L and dAB_L are the elongation vector and it derivation in local
    fixed frame.
    R_0L is the rotation matrix between body frame and reference frame.
    k and c are the constant behaviour laws (stiffness and damping).

    Attributes
    ----------
    label : string
        Name given to the interaction instance.
    n_c     : int
        Number of constrans equations.
    ind_c   : np.array n_c x 1
        Indexes of this interaction in algebric system equation of multibody.
    tag_S   : list of strings
        Tag of all solid imply in this interaction.
    tag_F   : list of strings
        Tag of all frame imply in this interaction.
        The first frame is linked to the first solid, the second frame to the
        second solid, etc.
    OP_R0   : np.array 3 x 1
        Coordinate of fixed frame in reference frame.
    R_0L    : np.array 3 x 3
        Rotation matrix between local fixed frame and reference frame.
    ind_q1  : np.array 8 x 1
        Indexes position of first solid imply in diferential system equation of
        multibody.
    ind_dq1 : np.array 8 x 1
        Indexes velocity of first solid imply in diferential system equation of
        multibody.
    GP_Rs1  : np.array 3 x 1
        Local coordinate of frame of the first solid.
    kx_dep  : list of float
        Displacement values for the stiffness law in x direction.
    ky_dep  : list of float
        Displacement values for the stiffness law in y direction.
    kz_dep  : list of float
        Displacement values for the stiffness law in z direction.
    kx_F    : list of float
        Forces values for the stiffness law in z direction.
    ky_F    : list of float
        Forces values for the stiffness law in z direction.
    kz_F    : list of float
        Forces values for the stiffness law in z direction.
    cx_dep  : list of float
        Displacement values for the damping law in x direction.
    cy_dep  : list of float
        Displacement values for the damping law in y direction.
    cz_dep  : list of float
        Displacement values for the damping law in z direction.
    cx_F    : list of float
        Forces values for the damping law in z direction.
    cy_F    : list of float
        Forces values for the damping law in z direction.
    cz_F    : list of float
        Forces values for the damping law in z direction.
    """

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
        # Behaviour laws
        self.kx_dep = k['x_dep']
        self.kx_F   = k['x_F']
        self.ky_dep = k['y_dep']
        self.ky_F   = k['y_F']
        self.kz_dep = k['z_dep']
        self.kz_F   = k['z_F']

        self.cx_dep = c['x_dep']
        self.cx_F   = c['x_F']
        self.cy_dep = c['y_dep']
        self.cy_F   = c['y_F']
        self.cz_dep = c['z_dep']
        self.cz_F   = c['z_F']
        # Parameters set by the ._build() method
        self.GP_Rs1 = []

        self.ind_q1_q1 = []

        self.kx_dF  = []
        self.ky_dF  = []
        self.kz_dF  = []

        self.cx_dF  = []
        self.cy_dF  = []
        self.cz_dF  = []

    def _build(self, solids, param, info):
        # Solid
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.GP_Rs1  = f.position
        # Indexes initialization
        self.ind_q1  = s.ind_q
        self.ind_dq1 = s.ind_dq
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])
        # Behaviour law
        self.kx_dF  = np.diff(self.kx_F) / np.diff(self.kx_dep)
        self.ky_dF  = np.diff(self.ky_F) / np.diff(self.ky_dep)
        self.kz_dF  = np.diff(self.kz_F) / np.diff(self.kz_dep)

        self.cx_dF  = np.diff(self.cx_F) / np.diff(self.cx_dep)
        self.cy_dF  = np.diff(self.cy_F) / np.diff(self.cy_dep)
        self.cz_dF  = np.diff(self.cz_F) / np.diff(self.cz_dep)

    def fun(self, t, y, matrices):
        """
        Terms from BushingNL_F_1sFix (dynamic) for ivp solver.

        Complete the term B,C and D of matrices to the multibody model.
        B for the dynamic term and C, D for kinematic.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector
        Parameters
        ----------
        t : float
            Time instant.
        y : np.array of 1 x dimension 8.Nomber_of_bodies
            State vector of the multibody model.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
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
        Force     = np.zeros((3), dtype=y.dtype)
        Force[0]  = interpol_aug(self.kx_dep, self.kx_F, AB_L[0]) + interpol_aug(self.cx_dep, self.cx_F, d_AB_L[0])
        Force[1]  = interpol_aug(self.ky_dep, self.ky_F, AB_L[1]) + interpol_aug(self.cy_dep, self.cy_F, d_AB_L[1])
        Force[2]  = interpol_aug(self.kz_dep, self.kz_F, AB_L[2]) + interpol_aug(self.cz_dep, self.cz_F, d_AB_L[2])
        F_bushing = -self.R_0L @ Force
        # Virtual power
        P = virtual_power(F_bushing, zer3, q, GP_Rs1)
        # Matrix assembly
        matrices.B[ind_q1] += P
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from BushingNL_F_1sFix (dynamic) for the ivp solver.

        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector

        Jacobians :
        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

        Parameters
        ----------
        t : float
            Time instant.
        y : np.array of 1 x (2.dimension 8.Nomber_of_bodies)
            State vector of the multibody model.
        d2q : np.array of 1 x dimension 8.Nomber_of_bodies
            Second derivation of position vector of the multibody model.
        lamb : np.array of dimension 1 x Nomber_of_constrains
            Lagrange Multiplier of constrains equations.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        # Solid 1
        q  = y[ind_q1]
        dq = y[ind_dq1]

        GP_Rs1 = self.GP_Rs1

        # Position and Velocity term d_AB
        AB_L   = self.R_0L.T @ position(q, GP_Rs1) - self.OP_R0
        d_AB_L = self.R_0L.T @ velocity(q, dq, GP_Rs1)

        d_AB_q  = self.R_0L.T @ psi_v_3D(q, GP_Rs1)
        d_dAB_q = self.R_0L.T @ jac_psi_a_3D(dq, GP_Rs1)

        # Bushing force
        Force     = np.zeros((3))
        Force[0]  = interpol_aug(self.kx_dep, self.kx_F, AB_L[0]) + interpol_aug(self.cx_dep, self.cx_F, d_AB_L[0])
        Force[1]  = interpol_aug(self.ky_dep, self.ky_F, AB_L[1]) + interpol_aug(self.cy_dep, self.cy_F, d_AB_L[1])
        Force[2]  = interpol_aug(self.kz_dep, self.kz_F, AB_L[2]) + interpol_aug(self.cz_dep, self.cz_F, d_AB_L[2])
        F_bushing = -self.R_0L @ Force

        draid    = np.zeros((3))
        draid[0] = dico_search_aug(self.kx_dep, self.kx_dF, AB_L[0])
        draid[1] = dico_search_aug(self.ky_dep, self.ky_dF, AB_L[1])
        draid[2] = dico_search_aug(self.kz_dep, self.kz_dF, AB_L[2])
        damor    = np.zeros((3))
        damor[0] = dico_search_aug(self.cx_dep, self.cx_dF, d_AB_L[0])
        damor[1] = dico_search_aug(self.cy_dep, self.cy_dF, d_AB_L[1])
        damor[2] = dico_search_aug(self.cz_dep, self.cz_dF, d_AB_L[2])

        d_F_q  = -self.R_0L @ (draid * d_AB_q.T + damor * d_dAB_q.T).T
        d_F_dq = -self.R_0L @ (damor * d_AB_q.T).T
        # Jacobian virtual power
        P_q  = virtual_power( d_F_q, zer37, q, GP_Rs1) \
            + jac_psi_f_3D(F_bushing, zer3, GP_Rs1)
        P_dq = virtual_power( d_F_dq, zer37, q, GP_Rs1)
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1]  += P_q
        matrices.jac_dq[self.ind_q1_q1] += P_dq
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from BushingNL_F_1sFix (dynamic) for static solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector

        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

        Parameters
        ----------
        y : np.array of dimension 1 x 8.Nomber_of_bodies
            State vector of the multibody model.
        lamb : np.array of dimension 1 x Nomber_of_constrains
            Lagrange Multiplier of constrains equations.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
        # Indexes
        ind_q1 = self.ind_q1[:7]
        # Solid
        q = y[ind_q1]

        GP_Rs1 = self.GP_Rs1

        d_AB_q1 = -self.psi_v_3D(q,  GP_Rs1)

        # Position and Velocity term d_AB
        AB_L   = self.R_0L.T @ (position(q, GP_Rs1) - self.OP_R0)
        d_AB_q = self.R_0L.T @ psi_v_3D(q, GP_Rs1)
        # Bushing force
        Force     = np.zeros((3), dtype=y.dtype)
        Force[0]  = interpol_aug(self.kx_dep, self.kx_F, AB_L[0])
        Force[1]  = interpol_aug(self.ky_dep, self.ky_F, AB_L[1])
        Force[2]  = interpol_aug(self.kz_dep, self.kz_F, AB_L[2])
        F_bushing = -self.R_0L @ Force
        
        draid    = np.zeros((3))
        draid[0] = dico_search_aug(self.kx_dep, self.kx_dF, AB_L[0])
        draid[1] = dico_search_aug(self.ky_dep, self.ky_dF, AB_L[1])
        draid[2] = dico_search_aug(self.kz_dep, self.kz_dF, AB_L[2])

        d_F_q1 = -self.R_0L @ (draid * d_AB_q.T).T
        # Virtual power
        P1    = virtual_power(F_bushing, zer3, q, GP_Rs1)
        P1_q1 = virtual_power( d_F_q1, zer37, q, GP_Rs1) \
            + jac_psi_f_3D( F_bushing, zer3, GP_Rs1)

        # Matrix assembly
        matrices.B[ind_q1]                += P1
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        return matrices

    def newmark(self, t, y, lamb, matrices):                                    # Pas défini
        """
        Terms from BushingNL_F_1sFix (dynamic) for newmark solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector

        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

        Parameters
        ----------
        y : np.array of dimension 1 x 8.Nomber_of_bodies
            State vector of the multibody model.
        lamb : np.array of dimension 1 x Nomber_of_constrains
            Lagrange Multiplier of constrains equations.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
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
        # Jacobian of elongation and derivation
        d_AB_q  = self.R_0L.T @ psi_v_3D(q, GP_Rs1)
        d_dAB_q = self.R_0L.T @ jac_psi_a_3D(dq, GP_Rs1)
        # Bushing force
        Force     = np.zeros((3), dtype=y.dtype)
        Force[0]  = interpol_aug(self.kx_dep, self.kx_F, AB_L[0]) + interpol_aug(self.cx_dep, self.cx_F, d_AB_L[0])
        Force[1]  = interpol_aug(self.ky_dep, self.ky_F, AB_L[1]) + interpol_aug(self.cy_dep, self.cy_F, d_AB_L[1])
        Force[2]  = interpol_aug(self.kz_dep, self.kz_F, AB_L[2]) + interpol_aug(self.cz_dep, self.cz_F, d_AB_L[2])
        F_bushing = -self.R_0L @ Force
        # Jacobian of forces
        draid    = np.zeros((3))
        draid[0] = dico_search_aug(self.kx_dep, self.kx_dF, AB_L[0])
        draid[1] = dico_search_aug(self.ky_dep, self.ky_dF, AB_L[1])
        draid[2] = dico_search_aug(self.kz_dep, self.kz_dF, AB_L[2])
        damor    = np.zeros((3))
        damor[0] = dico_search_aug(self.cx_dep, self.cx_dF, d_AB_L[0])
        damor[1] = dico_search_aug(self.cy_dep, self.cy_dF, d_AB_L[1])
        damor[2] = dico_search_aug(self.cz_dep, self.cz_dF, d_AB_L[2])

        d_F_q  = -self.R_0L @ (draid * d_AB_q.T + damor * d_dAB_q.T).T
        d_F_dq = -self.R_0L @ (damor * d_AB_q.T).T
        # Virtual power
        P = virtual_power(F_bushing, zer3, q, GP_Rs1)
        # Jacobian virtual power
        P_q  = virtual_power( d_F_q, zer37, q, GP_Rs1) \
            + jac_psi_f_3D(F_bushing, zer3, GP_Rs1)
        P_dq = virtual_power( d_F_dq, zer37, q, GP_Rs1)
        # Matrix assembly
        matrices.B[ind_q1]                += P
        matrices.jac_q[self.ind_q1_q1]  += P_q
        matrices.jac_dq[self.ind_q1_q1] += P_dq
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = BushingNL_F_1sFix()
        i._copy(self)
        i.ind_c  = self.ind_c
        i.OP_R0  = self.OP_R0
        i.R_0L   = self.R_0L

        i.GP_Rs1 = self.GP_Rs1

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

        i.ind_q1_q1 = self.ind_q1_q1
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

        s += ".c.ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        return s


class BushingNL_M_1sFix(Interaction):
    """
    An interaction propagate forces between two solids.

    It's an interaction between a frame of a body and a frame fixed.
    If A is atached to the body and B the center of the fixed frame.
    The dynamic produced is given by :
        f = R_0L ( k(AB_L) + c(dAB_L))
    Where AB_L and dAB_L are the elongation vector and it derivation in local
    fixed frame.
    R_0L is the rotation matrix between body frame and reference frame.
    k and c are the constant behaviour laws (stiffness and damping).

    Attributes
    ----------
    label : string
        Name given to the interaction instance.
    n_c     : int
        Number of constrans equations.
    ind_c   : np.array n_c x 1
        Indexes of this interaction in algebric system equation of multibody.
    tag_S   : list of strings
        Tag of all solid imply in this interaction.
    tag_F   : list of strings
        Tag of all frame imply in this interaction.
        The first frame is linked to the first solid, the second frame to the
        second solid, etc.
    q0L     : np.array 4 x 1
        Quaternion for the rotation matrix between local fixed frame and
        reference frame.
    R_0L    : np.array 3 x 3
        Rotation matrix between local fixed frame and reference frame.
    ind_q1  : np.array 8 x 1
        Indexes position of first solid imply in diferential system equation of
        multibody.
    ind_dq1 : np.array 8 x 1
        Indexes velocity of first solid imply in diferential system equation of
        multibody.
    GP_Rs1  : np.array 3 x 1
        Local coordinate of frame of the first solid.
    kx_dep  : list of float
        Displacement values for the stiffness law in x direction.
    ky_dep  : list of float
        Displacement values for the stiffness law in y direction.
    kz_dep  : list of float
        Displacement values for the stiffness law in z direction.
    kx_F    : list of float
        Tork values for the stiffness law in z direction.
    ky_F    : list of float
        Tork values for the stiffness law in z direction.
    kz_F    : list of float
        Tork values for the stiffness law in z direction.
    cx_dep  : list of float
        Displacement values for the damping law in x direction.
    cy_dep  : list of float
        Displacement values for the damping law in y direction.
    cz_dep  : list of float
        Displacement values for the damping law in z direction.
    cx_F    : list of float
        Tork values for the damping law in z direction.
    cy_F    : list of float
        Tork values for the damping law in z direction.
    cz_F    : list of float
        Tork values for the damping law in z direction.
    """

    def __init__(self, tag_S="tag_S1", tag_F="tag_F1", R_0L=I_3, k=Nul_k, c=Nul_c):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Behaviour laws
        self.kx_dep = k['x_dep']
        self.kx_F   = k['x_F']
        self.ky_dep = k['y_dep']
        self.ky_F   = k['y_F']
        self.kz_dep = k['z_dep']
        self.kz_F   = k['z_F']

        self.cx_dep = c['x_dep']
        self.cx_F   = c['x_F']
        self.cy_dep = c['y_dep']
        self.cy_F   = c['y_F']
        self.cz_dep = c['z_dep']
        self.cz_F   = c['z_F']
        # Parameters set by the ._build() method
        self.R_0L   = R_0L
        self.q0L    = rotation_inv(R_0L)
        self.GP_Rs1 = []
        self.qs1l1  = []

        self.ind_q1_q1 = []
        self.ind_q1_p1 = []

        self.kx_dF  = []
        self.ky_dF  = []
        self.kz_dF  = []

        self.cx_dF  = []
        self.cy_dF  = []
        self.cz_dF  = []

    def _build(self, solids, param, info):
        # Solid
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.qs1l1   = f.p
        self.GP_Rs1  = f.position
        # Indexes initialization
        self.ind_q1  = s.ind_q
        self.ind_dq1 = s.ind_dq
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])
        self.ind_q1_p1 = np.ix_(self.ind_q1[:7], self.ind_q1[3:7])
        # Behaviour law
        self.kx_dF  = np.diff(self.kx_F) / np.diff(self.kx_dep)
        self.ky_dF  = np.diff(self.ky_F) / np.diff(self.ky_dep)
        self.kz_dF  = np.diff(self.kz_F) / np.diff(self.kz_dep)

        self.cx_dF  = np.diff(self.cx_F) / np.diff(self.cx_dep)
        self.cy_dF  = np.diff(self.cy_F) / np.diff(self.cy_dep)
        self.cz_dF  = np.diff(self.cz_F) / np.diff(self.cz_dep)

    def fun(self, t, y, matrices):
        """
        Terms from BushingNL_M_1sFix (dynamic) for ivp solver.

        Complete the term B,C and D of matrices to the multibody model.
        B for the dynamic term and C, D for kinematic.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector
        Parameters
        ----------
        t : float
            Time instant.
        y : np.array of 1 x dimension 8.Nomber_of_bodies
            State vector of the multibody model.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
        # Indexes
        ind_q  = self.ind_q1[:7]
        ind_dq = self.ind_dq1[:7]
        # Solid
        q  = y[ind_q]
        dq = y[ind_dq]

        GP_Rs1 = self.GP_Rs1

        p1    = q[3:]
        dp1   = dq[3:]
        q0l1_L = self.R_0L.T @ E_quat_plus(self.q0L) @ quat_product(p1, self.qs1l1)

        # angular speed
        omega_12RL = 2 * self.R_0L.T @ E_quat_plus(p1) @ dp1
        # Bushing force
        Moment    = np.zeros((3), dtype=y.dtype)
        Moment[0] = interpol_aug(self.kx_dep, self.kx_F, q0l1_L[0]) + interpol_aug(self.cx_dep, self.cx_F, omega_12RL[0])
        Moment[1] = interpol_aug(self.ky_dep, self.ky_F, q0l1_L[1]) + interpol_aug(self.cy_dep, self.cy_F, omega_12RL[1])
        Moment[2] = interpol_aug(self.kz_dep, self.kz_F, q0l1_L[2]) + interpol_aug(self.cz_dep, self.cz_F, omega_12RL[2])
        M_bushing = -self.R_0L @ Moment
        # Virtual power
        P = virtual_power(zer3, M_bushing, q, GP_Rs1)
        # Matrix assembly
        matrices.B[ind_q] += P
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from BushingNL_M_1sFix (dynamic) for the ivp solver.

        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector

        Jacobians :
        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

        Parameters
        ----------
        t : float
            Time instant.
        y : np.array of 1 x (2.dimension 8.Nomber_of_bodies)
            State vector of the multibody model.
        d2q : np.array of 1 x dimension 8.Nomber_of_bodies
            Second derivation of position vector of the multibody model.
        lamb : np.array of dimension 1 x Nomber_of_constrains
            Lagrange Multiplier of constrains equations.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
        # Indexes
        ind_q  = self.ind_q1[:7]
        ind_dq = self.ind_dq1[:7]
        # Solid 1
        q  = y[ind_q]
        dq = y[ind_dq]

        GP_Rs1 = self.GP_Rs1

        p1       = q[3:]
        dp1      = dq[3:]
        d_q0l1_q1 = self.R_0L.T @ E_quat_plus(self.q0L) @ quat_minus(self.qs1l1)
        q0l1_L    = d_q0l1_q1 @ p1


        # Angular speed
        d_omega_12R0_q1  = -2 * self.R_0L.T @ self.E_quat_plus(dp1)
        d_omega_12R0_dq1 =  2 * self.R_0L.T @ self.E_quat_plus(p1)
        omega_12RL       = d_omega_12R0_dq1 @ dp1


        # Bushing force
        Moment    = np.zeros((3))
        Moment[0] = interpol_aug(self.kx_dep, self.kx_F, q0l1_L[0]) + interpol_aug(self.cx_dep, self.cx_F, omega_12RL[0])
        Moment[1] = interpol_aug(self.ky_dep, self.ky_F, q0l1_L[1]) + interpol_aug(self.cy_dep, self.cy_F, omega_12RL[1])
        Moment[2] = interpol_aug(self.kz_dep, self.kz_F, q0l1_L[2]) + interpol_aug(self.cz_dep, self.cz_F, omega_12RL[2])
        M_bushing = -self.R_0L @ Moment

        draid    = np.zeros((3))
        draid[0] = dico_search_aug(self.kx_dep, self.kx_dF, q0l1_L[0])
        draid[1] = dico_search_aug(self.ky_dep, self.ky_dF, q0l1_L[1])
        draid[2] = dico_search_aug(self.kz_dep, self.kz_dF, q0l1_L[2])
        damor    = np.zeros((3))
        damor[0] = dico_search_aug(self.cx_dep, self.cx_dF, omega_12RL[0])
        damor[1] = dico_search_aug(self.cy_dep, self.cy_dF, omega_12RL[1])
        damor[2] = dico_search_aug(self.cz_dep, self.cz_dF, omega_12RL[2])
        d_M_q1   = -self.R_0L @ (draid * d_q0l1_q1.T + damor * d_omega_12R0_q1.T).T
        d_M_dq1  = -self.R_0L @ (damor * d_omega_12R0_dq1.T).T

        # Jacobian virtual power
        P1_q1         = jac_psi_f_3D(zer3, M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q, GP_Rs1)
        P1_dq1        = virtual_power(zer34,  d_M_dq1, q, GP_Rs1)

        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        matrices.jac_dq[self.ind_q1_p1] += P1_dq1
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from BushingNL_M_1sFix (dynamic) for static solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector

        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

        Parameters
        ----------
        y : np.array of dimension 1 x 8.Nomber_of_bodies
            State vector of the multibody model.
        lamb : np.array of dimension 1 x Nomber_of_constrains
            Lagrange Multiplier of constrains equations.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
        # Indexes
        ind_q1 = self.ind_q1[:7]
        # Solid
        q1 = y[ind_q1]

        GP_Rs1 = self.GP_Rs1

        # Quaternion
        p1       = q1[3:]
        d_q0l1_q1 = self.R_0L.T @ E_quat_plus(self.q0L) @ quat_minus(self.qs1l1)
        q0l1_L    = d_q0l1_q1 @ p1

        # Bushing force
        Moment        = np.zeros((3), dtype=y.dtype)
        Moment[0]     = interpol_aug(self.kx_dep, self.kx_F, q0l1_L[0])
        Moment[1]     = interpol_aug(self.ky_dep, self.ky_F, q0l1_L[1])
        Moment[2]     = interpol_aug(self.kz_dep, self.kz_F, q0l1_L[2])
        M_bushing     = -self.R_0L @ Moment

        draid    = np.zeros((3))
        draid[0] = dico_search_aug(self.kx_dep, self.kx_dF, q0l1_L[0])
        draid[1] = dico_search_aug(self.ky_dep, self.ky_dF, q0l1_L[1])
        draid[2] = dico_search_aug(self.kz_dep, self.kz_dF, q0l1_L[2])
        d_M_q1   = -self.R_0L @ (draid * d_q0l1_q1.T).T
        # Virtual power
        P1 = virtual_power(zer3,  M_bushing, q1, GP_Rs1)

        P1_q1         = jac_psi_f_3D(zer3, M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q1, GP_Rs1)

        # Matrix assembly
        matrices.B[ind_q1]                += P1
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        return matrices

    def newmark(self, t, y, lamb, matrices):                                    # Pas défini
        """
        Terms from BushingNL_M_1sFix (dynamic) for newmark solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier
        d2q  : second derivation of state vector

        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

        Parameters
        ----------
        y : np.array of dimension 1 x 8.Nomber_of_bodies
            State vector of the multibody model.
        lamb : np.array of dimension 1 x Nomber_of_constrains
            Lagrange Multiplier of constrains equations.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """
        # Indexes
        ind_q  = self.ind_q1[:7]
        ind_dq = self.ind_dq1[:7]
        # Solid
        q  = y[ind_q]
        dq = y[ind_dq]

        GP_Rs1 = self.GP_Rs1

        p1    = q[3:]
        dp1   = dq[3:]
        d_q0l1_q1 = self.R_0L.T @ E_quat_plus(self.q0L) @ quat_minus(self.qs1l1)
        q0l1_L    = d_q0l1_q1 @ p1

        # angular speed
        d_omega_12R0_q1  = -2 * self.R_0L.T @ E_quat_plus(dp1)
        d_omega_12R0_dq1 =  2 * self.R_0L.T @ E_quat_plus(p1)
        omega_12RL       = d_omega_12R0_dq1 @ dp1
        # Bushing force
        Moment    = np.zeros((3), dtype=y.dtype)
        Moment[0] = interpol_aug(self.kx_dep, self.kx_F, q0l1_L[0]) + interpol_aug(self.cx_dep, self.cx_F, omega_12RL[0])
        Moment[1] = interpol_aug(self.ky_dep, self.ky_F, q0l1_L[1]) + interpol_aug(self.cy_dep, self.cy_F, omega_12RL[1])
        Moment[2] = interpol_aug(self.kz_dep, self.kz_F, q0l1_L[2]) + interpol_aug(self.cz_dep, self.cz_F, omega_12RL[2])
        M_bushing = -self.R_0L @ Moment
        # Jacobian of bushing tork
        draid    = np.zeros((3))
        draid[0] = dico_search_aug(self.kx_dep, self.kx_dF, q0l1_L[0])
        draid[1] = dico_search_aug(self.ky_dep, self.ky_dF, q0l1_L[1])
        draid[2] = dico_search_aug(self.kz_dep, self.kz_dF, q0l1_L[2])

        damor    = np.zeros((3))
        damor[0] = dico_search_aug(self.cx_dep, self.cx_dF, omega_12RL[0])
        damor[1] = dico_search_aug(self.cy_dep, self.cy_dF, omega_12RL[1])
        damor[2] = dico_search_aug(self.cz_dep, self.cz_dF, omega_12RL[2])

        d_M_q1   = -self.R_0L @ (draid * d_q0l1_q1.T + damor * d_omega_12R0_q1.T).T
        d_M_dq1  = -self.R_0L @ (damor * d_omega_12R0_dq1.T).T
        # Virtual power
        P = virtual_power(zer3, M_bushing, q, GP_Rs1)
        # Jacobian virtual power
        P1_q1         = jac_psi_f_3D(zer3, M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q, GP_Rs1)
        P1_dq1        = virtual_power(zer34,  d_M_dq1, q, GP_Rs1)
        # Matrix assembly
        matrices.B[ind_q]                 += P
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        matrices.jac_dq[self.ind_q1_p1] += P1_dq1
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

        i.ind_q1_q1 = self.ind_q1_q1
        i.ind_q1_p1 = self.ind_q1_p1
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

        s += ".c.ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        s += ".c.ind_q1_p1  = {}\n".format(self.ind_q1_p1)
        return s