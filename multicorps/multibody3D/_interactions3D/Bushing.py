# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F.RENAUD and A.DEBARBOUILLE
"""

import numpy as np
from .._utils3D import I_3, zer3, zer34, zer37, I_43_inf, \
    quat_tilde, quat_product, E_quat_plus, E_quat_minus, quat_minus, quat_conjugate, \
    rotation, rotation_inv, position, velocity, psi_v_3D, \
    jac_psi_a_3D, jac_psi_f_3D, virtual_power
from .._interaction3D import Interaction


class Bushing_F_2s(Interaction):
    """
    An interaction propagate forces between two solids.

    It's an interaction between frames of distinct bodies.
    If A is atached to the first body and B the second one.
    The dynamic produced is given by :
    
    f = R_0L1 ( k.AB_L1 + c.dAB_L1 )

    where AB_L1 and dAB_L1 are the elongation vector and it derivation in local
    frame of body 1
    R_0L1 is the rotation matrix between body frame 1 and reference frame.
    k and c are the constant behaviour laws (stiffness and damping).

    Attributes
    ----------
    label   : string
        Name given to the interaction instance
    n_c     : int
        number of constrans equations
    ind_c   : np.array n_c x 1
        Indexes of this interaction in algebric system equation of multibody
    tag_S   : list of strings
        Tag of all solid imply in this interaction
    tag_F   : list of strings
        Tag of all frame imply in this interaction
        The first frame is linked to the first solid, the second frame to the
        second solid, etc.
    ind_q1  : np.array 8 x 1
        Indexes position of first solid imply in diferential system equation of multibody
    ind_dq1 : np.array 8 x 1
        Indexes velocity of first solid imply in diferential system equation of multibody
    GP_Rs1  : np.array 3 x 1
        Local coordinate of frame of the first solid
    ind_q2  : np.array 8 x 1
        Indexes position of second solid imply in diferential system equation of multibody
    ind_dq2 : np.array 8 x 1
        Indexes velocity of second solid imply in diferential system equation of multibody
    GP_Rs2  : np.array 3 x 1
        Local coordinate of frame of the second solid
    k       : float
        Constant stiffness
    c       : float
        Constant danmping

    """

    def __init__(self, tag_S=["tag_S1", "tag_S2"], tag_F=["tag_F1", "tag_F2"],
                 k=1, c=1):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Behaviour laws
        self.k = k
        self.c = c
        # Parameters set by the ._build() method
        self.GP_Rs1  = []

        self.ind_q2  = []
        self.ind_dq2 = []
        self.GP_Rs2  = []

        self.ind_q1_q1 = []
        self.ind_q1_q2 = []
        self.ind_q2_q1 = []
        self.ind_q2_q2 = []

    def _build(self, solids, param, info):
        # Solid 1
        s1 = solids[self.tag_S[0]]
        f1 = s1.frames[self.tag_F[0]]
        self.GP_Rs1  = f1.position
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

    def fun(self, t, y, matrices):
        """
        Terms from Bushing_F_2s (dynamic) for ivp solver.

        Complete the term B,C and D of matrices to the multibody model.
        B for the dynamic term and C, D for kinematic.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.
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
        # Vectors force in reference frame and projected on state variables
        # with A the point defined by tag_F in Solid tag_S1
        # with B the point defined by tag_F in Solid tag_S2
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Position, velocity and quaternion of the Solid 1 and 2 tag_S
        # Solid 1 :
        q1  = y[ind_q1]
        dq1 = y[ind_dq1]
        p1  = q1[3:]
        # Solid 2 :
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Residue :
        # Other vectors
        GB     = position(q2, GP_Rs2)
        d_GaB  = velocity(q2, dq2, GP_Rs2) - dq1[:3]
        # Rotation rate
        Omg_01 = 2 * E_quat_plus(p1) @ dq1[3:]
        # Elongation and derivation term
        AB     = GB - position(q1, GP_Rs1)
        d_AB   = -np.cross(Omg_01, GB - q1[:3]) + d_GaB
        # Bushing force
        F_bushing = self.k * AB + self.c * d_AB
        # Virtual power
        P1 = virtual_power( F_bushing, zer3, q1, GP_Rs1)
        P2 = virtual_power(-F_bushing, zer3, q2, GP_Rs2)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.B[ind_q2] += P2
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from Bushing_F_2s (dynamic) for the ivp solver.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

        Jacobians :
        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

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
        # Jacobian of force in reference frame and projected on state variables
        # with A the point defined by tag_F in Solid tag_S1
        # with B the point defined by tag_F in Solid tag_S2
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Position, velocity and quaternion of the Solid 1 and 2 tag_S
        # Solid 1 :
        q1  = y[ind_q1]
        p1  = q1[3:]
        dq1 = y[ind_dq1]
        dp1 = dq1[3:]
        R10 = rotation(p1)
        # Solid 2 :
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Residue :
        # Other vectors
        GB       = position(q2, GP_Rs2)
        d_GaB    = velocity(q2, dq2, GP_Rs2) - dq1[:3]
        GaB_comp = I_43_inf @ (GB - q1[:3])
        GaB_t    = quat_tilde(GaB_comp)
        # Rotation rate
        Omg_01   = 2 * I_43_inf @ E_quat_plus(p1) @ dp1
        Omg_01_t = quat_tilde(Omg_01)
        # Elongation and derivation term
        AB       =  GB - position(q1, GP_Rs1)
        d_AB     = - Omg_01_t @ (GB - q1[:3]) + d_GaB
        # Jacobian of Elongation terms
        d_AB_q1          = -psi_v_3D(q1,  GP_Rs1)
        d_AB_q2          =  psi_v_3D(q2,  GP_Rs2)
        d_dAB_q1         =  zer37.copy()
        d_dAB_q1[:, :3]  =  Omg_01_t
        d_dAB_q1[:, 3:]  = -2 * GaB_t @ E_quat_plus(dp1)
        d_dAB_q2         = -Omg_01_t @ psi_v_3D(q2,  GP_Rs2) + jac_psi_a_3D(dq2, GP_Rs2)
        d_dAB_dq1        =  zer37.copy()
        d_dAB_dq1[:, :3] = -I_3.copy()
        d_dAB_dq1[:, 3:] =  2 * GaB_t @ E_quat_plus(p1)
        d_dAB_dq2        =  psi_v_3D(q2,  GP_Rs2)
        # Bushing force
        F_bushing = self.k * AB + self.c * d_AB
        # Jacobian of force term
        d_F_q1    = self.k * d_AB_q1 + self.c * d_dAB_q1
        d_F_q2    = self.k * d_AB_q2 + self.c * d_dAB_q2
        d_F_dq1   = self.c * d_dAB_dq1
        d_F_dq2   = self.c * d_dAB_dq2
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
        # ---------------------------------------------------------------------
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
        Terms from Bushing_F_2s (dynamic) for static solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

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
        # Vectors force and its jacobian in reference frame and projected on state variables
        # with A the point defined by tag_F in Solid tag_S1
        # with B the point defined by tag_F in Solid tag_S2
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        # Position of the interaction in Solid 1 and 2 tag_S
        # Solid 1 :
        q1  = y[ind_q1]
        # Solid 2 :
        q2  = y[ind_q2]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Residue :
        # Position term
        AB = position(q2, GP_Rs2) - position(q1, GP_Rs1)
        # Jacobian of Elongation term
        d_AB_q1 = -psi_v_3D(q1,  GP_Rs1)
        d_AB_q2 =  psi_v_3D(q2,  GP_Rs2)
        # Bushing force
        F_bushing = self.k * AB
        d_F_q1    = self.k * d_AB_q1
        d_F_q2    = self.k * d_AB_q2
        # Virtual power
        P1 = virtual_power( F_bushing, zer3, q1, GP_Rs1)
        P2 = virtual_power(-F_bushing, zer3, q2, GP_Rs2)
        # Jacobian of virtual power term
        P1_q1  = virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + jac_psi_f_3D( F_bushing, zer3, GP_Rs1)
        P1_q2  = virtual_power( d_F_q2, zer37, q1, GP_Rs1)
        P2_q1  = virtual_power(-d_F_q1, zer37, q2, GP_Rs2)
        P2_q2  = virtual_power(-d_F_q2, zer37, q2, GP_Rs2) \
            + jac_psi_f_3D(-F_bushing, zer3, GP_Rs2)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.B[ind_q1]                += P1
        matrices.B[ind_q2]                += P2
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        matrices.jac_q[self.ind_q1_q2]  += P1_q2
        matrices.jac_q[self.ind_q2_q1]  += P2_q1
        matrices.jac_q[self.ind_q2_q2]  += P2_q2
        return matrices

    def newmark(self, t, y, lamb, matrices):
        """
        Terms from Bushing_F_2s (dynamic) for newmark solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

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
        # Vectors force and its jacobian in reference frame and projected on state variables
        # with A the point defined by tag_F in Solid tag_S1
        # with B the point defined by tag_F in Solid tag_S2
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Position and velocity of the Solid 1 and 2 tag_S
        # Solid 1 :
        q1  = y[ind_q1]
        dq1 = y[ind_dq1]
        # Solid 2 :
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Residue :
        # Elongation and derivation term
        AB   = position(q2, GP_Rs2)      - position(q1, GP_Rs1)
        d_AB = velocity(q2, dq2, GP_Rs2) - velocity(q1, dq1, GP_Rs1)
        # Jacobian of Elongation terms
        d_AB_q1  = -psi_v_3D(q1,  GP_Rs1)
        d_AB_q2  =  psi_v_3D(q2,  GP_Rs2)
        d_dAB_q1 = -psi_v_3D(dq1, GP_Rs1)
        d_dAB_q2 =  psi_v_3D(dq2, GP_Rs2)
        d_dAB_q1[:, :3] = 0
        d_dAB_q2[:, :3] = 0
        # Bushing force
        F_bushing = self.k * AB + self.c * d_AB
        # Jacobian of force term
        d_F_q1    = self.k * d_AB_q1 + self.c * d_dAB_q1
        d_F_q2    = self.k * d_AB_q2 + self.c * d_dAB_q2
        d_F_dq1   = self.c * d_AB_q1
        d_F_dq2   = self.c * d_AB_q2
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
        # ---------------------------------------------------------------------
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
        i = Bushing_F_2s()
        i._copy(self)
        i.ind_c   = self.ind_c

        i.GP_Rs1  = self.GP_Rs1

        i.ind_q2  = self.ind_q2
        i.ind_dq2 = self.ind_dq2
        i.GP_Rs2  = self.GP_Rs2

        i.k       = self.k
        i.c       = self.c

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

        s += ".ind_q2 \t = {}\n".format(self.ind_q2)
        s += ".ind_dq2  = {}\n".format(self.ind_dq2)
        s += ".GP_Rs2  = {}\n".format(self.GP_Rs2)

        s += ".k  = {}\n".format(self.k)
        s += ".c  = {}\n".format(self.c)

        s += ".ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        s += ".ind_q1_q2  = {}\n".format(self.ind_q1_q2)
        s += ".ind_q2_q1  = {}\n".format(self.ind_q2_q1)
        s += ".ind_q2_q2  = {}\n".format(self.ind_q2_q2)
        return s


class Bushing_M_2s(Interaction):
    """
    An interaction propagate tork between two solids.

    It's an interaction between frames of distinct bodies.
    If A is atached to the first body and B the second one.
    The dynamic produced is given by :

    f = R_0L1 ( k.pv_0L1 + c.w_0L1 )

    where pv_0L1 and w_0L1 are the quaternion of the rotation between both
    frames and rotation rate given in local frame of body 1
    R_0L1 is the rotation matrix between body frame 1 and reference frame.
    k and c are the constant behaviour laws (stiffness and damping).

    Attributes
    ----------
    label   : string
        Name given to the interaction instance
    n_c     : int
        number of constrans equations
    ind_c   : np.array n_c x 1
        Indexes of this interaction in algebric system equation of multibody
    tag_S   : list of strings
        Tag of all solid imply in this interaction
    tag_F   : list of strings
        Tag of all frame imply in this interaction
        The first frame is linked to the first solid, the second frame to the
        second solid, etc.
    ind_q1  : np.array 8 x 1
        Indexes position of first solid imply in diferential system equation of multibody
    ind_dq1 : np.array 8 x 1
        Indexes velocity of first solid imply in diferential system equation of multibody
    GP_Rs1  : np.array 3 x 1
        Local coordinate of frame of the first solid
    qs1l1   : np.array 4 x 1
        Quaternion for the local rotation of the frame of the body and the
        reference frame of the body 1
    ind_q2  : np.array 8 x 1
        Indexes position of second solid imply in diferential system equation of multibody
    ind_dq2 : np.array 8 x 1
        Indexes velocity of second solid imply in diferential system equation of multibody
    GP_Rs2  : np.array 3 x 1
        Local coordinate of frame of the second solid
    qs2l2   : np.array 4 x 1
        Quaternion for the local rotation of the frame of the body and the
        reference frame of the body 2
    k       : float
        Constant stiffness
    c       : float
        Constant danmping

    """

    def __init__(self, tag_S=["tag_S1", "tag_S2"], tag_F=["tag_F1", "tag_F2"],
                 k=1, c=1):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Behaviour laws
        self.k = k
        self.c = c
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

    def fun(self, t, y, matrices):
        """
        Terms from Bushing_M_2s (dynamic) for ivp solver.

        Complete the term B,C and D of matrices to the multibody model.
        B for the dynamic term and C, D for kinematic.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.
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
        # Vector tork in reference frame and projected on state variables
        # with A the point defined by tag_F in Solid tag_S1
        # with B the point defined by tag_F in Solid tag_S2
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Position, velocity and quaternion of the Solid 1 and 2 tag_S
        # Solid 1 :
        q1   = y[ind_q1]
        dq1  = y[ind_dq1]
        p1  =  q1[3:]
        dp1 = dq1[3:]
        # Solid 2 :
        q2   = y[ind_q2]
        dq2  = y[ind_dq2]
        p2  =  q2[3:]
        dp2 = dq2[3:]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Residue :
        # Quaternion of local rotation and rotation matrix
        q0l2  = quat_product(p2, self.qs2l2)
        q0l1  = quat_product(p1, self.qs1l1)
        theta = 2 * E_quat_plus(q0l1) @ q0l2
        # Rotation rate
        omega_12R0 = 2 * (E_quat_plus(p2) @ dp2 - E_quat_plus(p1) @ dp1)
        # Bushing tork
        M_bushing = self.c * omega_12R0 + self.k * theta
        # Virtual power
        P1 = virtual_power(zer3,  M_bushing, q1, GP_Rs1)
        P2 = virtual_power(zer3, -M_bushing, q2, GP_Rs2)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.B[ind_q2] += P2
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from Bushing_M_2s (dynamic) for the ivp solver.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

        Jacobians :
        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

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
        # jacobian of tork in reference frame and projected on state variables
        # with A the point defined by tag_F in Solid tag_S1
        # with B the point defined by tag_F in Solid tag_S2
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Position, velocity and quaternion of the Solid 1 and 2 tag_S
        # Solid 1 :
        q1   = y[ind_q1]
        dq1  = y[ind_dq1]
        p1  =  q1[3:]
        dp1 = dq1[3:]
        # Solid 2 :
        q2   = y[ind_q2]
        dq2  = y[ind_dq2]
        p2  =  q2[3:]
        dp2 = dq2[3:]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Residue :
        # Quaternion of local rotation and rotation matrix
        q0l2       = quat_product(p2, self.qs2l2)
        q0l1       = quat_product(p1, self.qs1l1)
        theta      = E_quat_plus(q0l1) @ q0l2
        # Jacobian of quaternions
        d_ql1l2_q1 = - 2 * E_quat_plus(q0l2) @ quat_minus(self.qs1l1)
        d_ql1l2_q2 =   2 * E_quat_plus(q0l1) @ quat_minus(self.qs2l2)
        # Rotation rate
        omega_12R0 = 2 * (E_quat_plus(p2) @ dp2 - E_quat_plus(p1) @ dp1)
        # Jacobian of rotation rate
        d_omega_12R0_q1  =  2 * E_quat_plus(dp1)
        d_omega_12R0_q2  = -2 * E_quat_plus(dp2)
        d_omega_12R0_dq1 = -2 * E_quat_plus(p1)
        d_omega_12R0_dq2 =  2 * E_quat_plus(p2)
        # Bushing tork
        M_bushing = self.k * theta + self.c * omega_12R0
        # Jacobian of bushing tork
        d_M_q1  = self.k * d_ql1l2_q1 + self.c * d_omega_12R0_q1
        d_M_q2  = self.k * d_ql1l2_q2 + self.c * d_omega_12R0_q2
        d_M_dq1 = self.c * d_omega_12R0_dq1
        d_M_dq2 = self.c * d_omega_12R0_dq2
        # Jacobian virtual power
        P1_q1         = jac_psi_f_3D(zer3,  M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q1, GP_Rs1)
        P1_q2         = virtual_power(zer34,  d_M_q2, q1, GP_Rs1)
        P2_q1         = virtual_power(zer34, -d_M_q1, q2, GP_Rs2)
        P2_q2         = jac_psi_f_3D(zer3, -M_bushing, GP_Rs2)
        P2_q2[:, 3:] += virtual_power(zer34, -d_M_q2, q2, GP_Rs2)

        P1_dq1 = virtual_power(zer34,  d_M_dq1, q1, GP_Rs1)
        P1_dq2 = virtual_power(zer34,  d_M_dq2, q1, GP_Rs1)
        P2_dq1 = virtual_power(zer34, -d_M_dq1, q2, GP_Rs2)
        P2_dq2 = virtual_power(zer34, -d_M_dq2, q2, GP_Rs2)
        # ---------------------------------------------------------------------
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
        Terms from Bushing_M_2s (dynamic) for static solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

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
        # Vectors tork and it jacobian in reference frame and projected on state variables
        # with A the point defined by tag_F in Solid tag_S1
        # with B the point defined by tag_F in Solid tag_S2
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1 = self.ind_q1[:7]
        ind_q2 = self.ind_q2[:7]
        # Position, velocity and quaternion of the Solid 1 and 2 tag_S
        # Solid 1 :
        q1  = y[ind_q1]
        p1 = q1[3:]
        # Solid 2 :
        q2  = y[ind_q2]
        p2 = q2[3:]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Residue :
        # Quaternion of local rotation and rotation matrix
        q0l2       = quat_product(p2, self.qs2l2)
        q0l1       = quat_product(p1, self.qs1l1)
        theta      = E_quat_plus(q0l1) @ q0l2
        # Jacobian of quaternion
        d_theta_q1 = -2 * E_quat_plus(q0l2) @ quat_minus(self.qs1l1)
        d_theta_q2 =  2 * E_quat_plus(q0l1) @ quat_minus(self.qs2l2)
        # Bushing force
        M_bushing = self.k * theta
        # Jacobian of bushing force
        d_M_q1 = self.k * d_theta_q1
        d_M_q2 = self.k * d_theta_q2
        # Virtual power
        P1 = virtual_power(zer3,  M_bushing, q1, GP_Rs1)
        P2 = virtual_power(zer3, -M_bushing, q2, GP_Rs2)

        P1_q1         = jac_psi_f_3D(zer3,  M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q1, GP_Rs1)
        P1_q2         = virtual_power(zer34,  d_M_q2, q1, GP_Rs1)
        P2_q1         = virtual_power(zer34, -d_M_q1, q2, GP_Rs2)
        P2_q2         = jac_psi_f_3D(zer3, -M_bushing, GP_Rs2)
        P2_q2[:, 3:] += virtual_power(zer34, -d_M_q2, q2, GP_Rs2)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.B[ind_q2] += P2

        matrices.jac_q[self.ind_q1_q1] += P1_q1
        matrices.jac_q[self.ind_q1_p2] += P1_q2
        matrices.jac_q[self.ind_q2_p1] += P2_q1
        matrices.jac_q[self.ind_q2_q2] += P2_q2
        return matrices

    def newmark(self, t, y, lamb, matrices):
        """
        Terms from Bushing_M_2s (dynamic) for newmark solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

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
        # Vectors tork and it jacobian in reference frame and projected on state variables
        # with A the point defined by tag_F in Solid tag_S1
        # with B the point defined by tag_F in Solid tag_S2
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Position of the interaction in Solid 1 and 2 tag_S
        # Solid 1 :
        q1   = y[ind_q1]
        dq1  = y[ind_dq1]
        p1  =  q1[3:]
        dp1 = dq1[3:]
        # Solid 2 :
        q2   = y[ind_q2]
        dq2  = y[ind_dq2]
        p2  =  q2[3:]
        dp2 = dq2[3:]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Residue :
        # Quaternion of local rotation and rotation matrix
        q0l2       = quat_product(p2, self.qs2l2)
        q0l1       = quat_product(p1, self.qs1l1)
        theta      = 2 * quat_product(quat_conjugate(q0l1), q0l2)
        # Jacobian of quaternions
        d_theta_q1 = - 2 * E_quat_plus(q0l2) @ quat_minus( self.qs1l1)
        d_theta_q2 =   2 * E_quat_plus( q0l1) @ quat_minus(self.qs2l2)
        # Rotation rate
        omega_12R0 = 2 * (E_quat_plus(p2) @ dp2 - E_quat_plus(p1) @ dp1)
        # Jacobian of rotation rate
        d_omega_12R0_q1  =  2 * E_quat_plus(dp1)
        d_omega_12R0_q2  = -2 * E_quat_plus(dp2)
        d_omega_12R0_dq1 = -2 * E_quat_plus(p1)
        d_omega_12R0_dq2 =  2 * E_quat_plus(p2)
        # Bushing tork
        M_bushing = self.k * theta[1:] + self.c * omega_12R0
        # Jacobian of tork term
        d_M_q1  = self.k * d_theta_q1 + self.c * d_omega_12R0_q1
        d_M_q2  = self.k * d_theta_q2 + self.c * d_omega_12R0_q2
        d_M_dq1 = self.c * d_omega_12R0_dq1
        d_M_dq2 = self.c * d_omega_12R0_dq2
        # Virtual power
        P1 = virtual_power(zer3,  M_bushing, q1, GP_Rs1)
        P2 = virtual_power(zer3, -M_bushing, q2, GP_Rs2)
        # Jacobian virtual power
        P1_q1         = jac_psi_f_3D(zer3,  M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q1, GP_Rs1)
        P1_q2         = virtual_power(zer34,  d_M_q2, q1, GP_Rs1)
        P2_q1         = virtual_power(zer34, -d_M_q1, q2, GP_Rs2)
        P2_q2         = jac_psi_f_3D(zer3, -M_bushing, GP_Rs2)
        P2_q2[:, 3:] += virtual_power(zer34, -d_M_q2, q2, GP_Rs2)

        P1_dq1 = virtual_power(zer34,  d_M_dq1, q1, GP_Rs1)
        P1_dq2 = virtual_power(zer34,  d_M_dq2, q1, GP_Rs1)
        P2_dq1 = virtual_power(zer34, -d_M_dq1, q2, GP_Rs2)
        P2_dq2 = virtual_power(zer34, -d_M_dq2, q2, GP_Rs2)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.B[ind_q2] += P2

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
        i = Bushing_M_2s()
        i._copy(self)
        i.ind_c   = self.ind_c

        i.GP_Rs1  = self.GP_Rs1
        i.qs1l1   = self.qs1l1

        i.ind_q2  = self.ind_q2
        i.ind_dq2 = self.ind_dq2
        i.GP_Rs2  = self.GP_Rs2
        i.qs2l2   = self.qs2l2

        i.k       = self.k
        i.c       = self.c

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

        s += ".k  = {}\n".format(self.k)
        s += ".c  = {}\n".format(self.c)

        s += ".ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        s += ".ind_q1_p1  = {}\n".format(self.ind_q1_p1)
        s += ".ind_q1_p2  = {}\n".format(self.ind_q1_p2)
        s += ".ind_q2_p1  = {}\n".format(self.ind_q2_p1)
        s += ".ind_q2_q2  = {}\n".format(self.ind_q2_q2)
        s += ".ind_q2_p2  = {}\n".format(self.ind_q2_p2)
        return s


class Bushing_F_1sFix(Interaction):
    """
    An interaction propagate forces between two solids.

    It's an interaction between a frame of a body and a frame fixed.
    If A is atached to the body and B the center of the fixed frame.
    The dynamic produced is given by :
    
    f = R_0L1 ( k.AB_L1 + c.dAB_L1 )

    where AB_L and dAB_L are the elongation vector and it derivation in local
    fixed frame
    R_0L is the rotation matrix between body frame and reference frame.
    k and c are the constant behaviour laws (stiffness and damping).

    Attributes
    ----------
    label   : string
        Name given to the interaction instance
    n_c     : int
        number of constrans equations
    ind_c   : np.array n_c x 1
        Indexes of this interaction in algebric system equation of multibody
    tag_S   : list of strings
        Tag of all solid imply in this interaction
    tag_F   : list of strings
        Tag of all frame imply in this interaction
        The first frame is linked to the first solid, the second frame to the
        second solid, etc.
    OP_R0   : np.array 3 x 1
        Coordinate of fixed frame in reference frame
    ind_q1  : np.array 8 x 1
        Indexes position of first solid imply in diferential system equation of multibody
    ind_dq1 : np.array 8 x 1
        Indexes velocity of first solid imply in diferential system equation of multibody
    GP_Rs1  : np.array 3 x 1
        Local coordinate of frame of the first solid
    k       : float
        Constant stiffness
    c       : float
        Constant danmping

    """

    def __init__(self, tag_S="tag_S1", tag_F="tag_F1", OP_R0=zer3, k=1, c=1):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Position of ball center in the galilean frame
        self.OP_R0 = OP_R0
        # Behaviour laws
        self.k = k
        self.c = c
        # Parameters set by the ._build() method
        self.GP_Rs1  = []

        self.ind_q1_q1 = []


    def _build(self, solids, param, info):
        # Solid
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.GP_Rs1  = f.position
        # Indexes initialization
        self.ind_q1  = s.ind_q
        self.ind_dq1 = s.ind_dq
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])

    def fun(self, t, y, matrices):
        """
        Terms from Bushing_F_1sFix (dynamic) for ivp solver.

        Complete the term B,C and D of matrices to the multibody model.
        B for the dynamic term and C, D for kinematic.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.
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
        # Vectors force in reference frame and projected on state variables
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        # Position, velocity of the Solid 1 tag_S
        q  = y[ind_q1]
        dq = y[ind_dq1]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Residue :
        # Elongation and derivation term
        AB   =  position(q, GP_Rs1) - self.OP_R0
        d_AB =  velocity(q, dq, GP_Rs1)
        # Bushing force
        F_bushing = -self.k * AB - self.c * d_AB
        # Virtual power
        P = virtual_power(F_bushing, zer3, q, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.B[ind_q1] += P
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from Bushing_F_1sFix (dynamic) for the ivp solver.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

        Jacobians :
        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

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
        # jacobian of force in reference frame and projected on state variables
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        # Position, velocity of the Solid 1 tag_S
        q  = y[ind_q1]
        dq = y[ind_dq1]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Residue :
        # Elongation and derivation term
        AB   =  position(q, GP_Rs1) - self.OP_R0
        d_AB =  velocity(q, dq, GP_Rs1)
        # Jacobian of Elongation terms
        d_AB_q  =  psi_v_3D(q, GP_Rs1)
        d_dAB_q =  jac_psi_a_3D(dq, GP_Rs1)
        # Bushing force
        F_bushing = -self.k * AB - self.c * d_AB
        # Jacobian of force term
        d_F_q  = -self.k * d_AB_q - self.c * d_dAB_q
        d_F_dq = -self.c * d_AB_q
        # Jacobian virtual power
        P_q  = virtual_power( d_F_q, zer37, q, GP_Rs1) \
            + jac_psi_f_3D(F_bushing, zer3, GP_Rs1)
        P_dq = virtual_power( d_F_dq, zer37, q, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1]  += P_q
        matrices.jac_dq[self.ind_q1_q1] += P_dq
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from Bushing_F_1sFix (dynamic) for static solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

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
        # Vectors force and it jacobian in reference frame and projected on state variables
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1 = self.ind_q1[:7]
        # Position of the interaction in Solid 1 tag_S
        q = y[ind_q1]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Residue :
        # Elongation and derivation term
        AB   =  position(q, GP_Rs1) - self.OP_R0
        # Jacobian of residue term
        d_AB_q1 =  psi_v_3D(q,  GP_Rs1)
        # Bushing force
        F_bushing = - self.k * AB
        # Jacobian of force term
        d_F_q1    = -self.k * d_AB_q1
        # Virtual power
        P1    = virtual_power(F_bushing, zer3, q, GP_Rs1)
        P1_q1 = virtual_power( d_F_q1, zer37, q, GP_Rs1) \
            + jac_psi_f_3D( F_bushing, zer3, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.B[ind_q1]                += P1
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        return matrices

    def newmark(self, t, y, lamb, matrices):
        """
        Terms from Bushing_F_1sFix (dynamic) for newmark solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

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
        # Vectors force and it jacobian in reference frame and projected on state variables
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        # Position, velocity of the Solid 1 tag_S
        q  = y[ind_q1]
        dq = y[ind_dq1]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Residue :
        # Elongation and derivation term
        AB   =  position(q, GP_Rs1) - self.OP_R0
        d_AB =  velocity(q, dq, GP_Rs1)
        # Jacobian of Elongation terms
        d_AB_q         =  psi_v_3D(q, GP_Rs1)
        d_dAB_q        =  psi_v_3D(dq, GP_Rs1)
        d_dAB_q[:, :3] = 0
        # Bushing force
        F_bushing = -self.k * AB - self.c * d_AB
        # Jacobian of force term
        d_F_q  = -self.k * d_AB_q - self.c * d_dAB_q
        d_F_dq = -self.c * d_AB_q
        # Virtual power
        P = virtual_power(F_bushing, zer3, q, GP_Rs1)
        # Jacobian virtual power
        P_q  = virtual_power( d_F_q, zer37, q, GP_Rs1) \
            + jac_psi_f_3D(F_bushing, zer3, GP_Rs1)
        P_dq = virtual_power( d_F_dq, zer37, q, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.B[ind_q1]                += P
        matrices.jac_q[self.ind_q1_q1]  += P_q
        matrices.jac_dq[self.ind_q1_q1] += P_dq
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = Bushing_F_1sFix()
        i._copy(self)
        i.ind_c  = self.ind_c
        i.OP_R0  = self.OP_R0

        i.GP_Rs1 = self.GP_Rs1

        i.k      = self.k
        i.c      = self.c

        i.ind_q1_q1 = self.ind_q1_q1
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

        s += ".ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        return s


class Bushing_M_1sFix(Interaction):
    """
    An interaction propagate forces between two solids.

    It's an interaction between a frame of a body and a frame fixed.
    If A is atached to the body and B the center of the fixed frame.
    The dynamic produced is given by :

    f = R_0L1 ( k.pv_0L1 + c.w_0L1 )

    where AB_L and dAB_L are the elongation vector and it derivation in local
    fixed frame
    R_0L is the rotation matrix between body frame and reference frame.
    k and c are the constant behaviour laws (stiffness and damping).

    Attributes
    ----------
    label   : string
        Name given to the interaction instance
    n_c     : int
        number of constrans equations
    ind_c   : np.array n_c x 1
        Indexes of this interaction in algebric system equation of multibody
    tag_S   : list of strings
        Tag of all solid imply in this interaction
    tag_F   : list of strings
        Tag of all frame imply in this interaction
        The first frame is linked to the first solid, the second frame to the
        second solid, etc.
    q0L     : np.array 4 x 1
        Quaternion for the rotation matrix between local fixed frame and reference frame
    R_0L    : np.array 3 x 3
        Rotation matrix between local fixed frame and reference frame
    ind_q1  : np.array 8 x 1
        Indexes position of first solid imply in diferential system equation of multibody
    ind_dq1 : np.array 8 x 1
        Indexes velocity of first solid imply in diferential system equation of multibody
    GP_Rs1  : np.array 3 x 1
        Local coordinate of frame of the first solid
    qs1l1   : np.array 4 x 1
        Quaternion for the local rotation of the frame of the body and the
        reference frame of the body 1
    k       : float
        Constant stiffness
    c       : float
        Constant danmping

    """

    def __init__(self, tag_S="tag_S1", tag_F="tag_F1", R_0L=I_3, k=1, c=1):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Behaviour laws
        self.k = k
        self.c = c
        # Parameters set by the ._build() method
        self.GP_Rs1 = []
        self.qs1l1  = []

        self.ind_q1_q1 = []
        self.ind_q1_p1 = []

        self.R_0L   = R_0L
        self.q0L    =  rotation_inv(R_0L)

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

    def fun(self, t, y, matrices):
        """
        Terms from Bushing_M_1sFix (dynamic) for ivp solver.

        Complete the term B,C and D of matrices to the multibody model.
        B for the dynamic term and C, D for kinematic.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.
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
        # Vectors tork in reference frame and projected on state variables
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q  = self.ind_q1[:7]
        ind_dq = self.ind_dq1[:7]
        # Position, velocity of the Solid 1 tag_S
        q    = y[ind_q]
        dq   = y[ind_dq]
        p1  = q[3:]
        dp1 = dq[3:]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # Quaternion of local rotation
        theta = 2 * E_quat_plus(self.q0L) @ quat_product(p1, self.qs1l1)
        # rotation rate
        omega_12R0 = 2 * E_quat_plus(p1) @ dp1
        # Bushing tork
        M_bushing = - (self.c * omega_12R0 + self.k * theta)
        # Virtual power
        P = virtual_power(zer3, M_bushing, q, GP_Rs1)
        # Matrix assembly
        matrices.B[ind_q] += P
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from Bushing_M_1sFix (dynamic) for the ivp solver.

        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

        Jacobians :
        [jac_q, jac_q] = [d(B           )/d(y) | d(B)/d(dy) ]
        A_q            = [d(C.T * Lambda)/d(y) | 0          ]
        C_q            = [d(C * d2q     )/d(y) | 0          ]
        D_q            = [d(D           )/d(y) | d(D)/d(dy) ]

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
        # Jacobian of tork in reference frame and projected on state variables
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        # Position, velocity of the Solid 1 tag_S
        q    = y[ind_q1]
        dq   = y[ind_dq1]
        p1  = q[3:]
        dp1 = dq[3:]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Residue :
        # Quaternion of local rotation
        d_theta_q1 = 2 * E_quat_plus(self.q0L) @ quat_minus(self.qs1l1)
        theta      = d_theta_q1 @ p1
        # Rotation rate
        omega_12R0 = 2 * E_quat_plus(p1) @ dp1
        # Jacobian of rotation rate
        d_omega_12R0_q1  = -2 * E_quat_plus(dp1)
        d_omega_12R0_dq1 =  2 * E_quat_plus(p1)
        # Bushing tork
        M_bushing = - (self.k * theta + self.c * omega_12R0)
        # Jacobian of bushing tork term
        d_M_q1  = - (self.k * d_theta_q1 + self.c * d_omega_12R0_q1)
        d_M_dq1 = - self.c * d_omega_12R0_dq1
        # Jacobian virtual power
        P1_q1         = jac_psi_f_3D(zer3, M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q, GP_Rs1)
        P1_dq1        = virtual_power(zer34,  d_M_dq1, q, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        matrices.jac_dq[self.ind_q1_p1] += P1_dq1
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from Bushing_M_1sFix (dynamic) for static solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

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
        # Vectors tork and it jacobian in reference frame and projected on state variables
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1 = self.ind_q1[:7]
        # Position, velocity of the Solid 1 tag_S
        q1  = y[ind_q1]
        p1 = q1[3:]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # Quaternion of local rotation
        d_theta_q1 = 2 * E_quat_plus(self.q0L) @ quat_minus(self.qs1l1)
        theta      = d_theta_q1 @ p1
        # Bushing tork
        M_bushing = - (self.k * theta)
        # Jacobian of bushing tork term
        d_M_q1  = - self.k * d_theta_q1
        # Virtual power
        P1 = virtual_power(zer3,  M_bushing, q1, GP_Rs1)
        # Jacobian of virtual power
        P1_q1         = self.jac_psi_f_3D(zer3, M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q1, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.B[ind_q1]                += P1
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        return matrices

    def newmark(self, t, y, lamb, matrices):
        """
        Terms from Bushing_M_1sFix (dynamic) for newmark solver.

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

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
        # Vectors tork and it jacobian in reference frame and projected on state variables
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        # Position, velocity of the Solid 1 tag_S
        q    = y[ind_q1]
        dq   = y[ind_dq1]
        p1  = q[3:]
        dp1 = dq[3:]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # Quaternion of local rotation
        d_theta_q1 = 2 * E_quat_plus(self.q0L) @ quat_minus(self.qs1l1)
        theta      = d_theta_q1 @ p1
        # rotation rate
        omega_12R0 = 2 * E_quat_plus(p1) @ dp1
        # Jacobian of rotation rate
        d_omega_12R0_q1  = -2 * E_quat_plus(dp1)
        d_omega_12R0_dq1 =  2 * E_quat_plus(p1)
        # Bushing tork
        M_bushing = - (self.k * theta + self.c * omega_12R0)
        # Jacobian of bushing tork term
        d_M_q1  = - (self.k * d_theta_q1 + self.c * d_omega_12R0_q1)
        d_M_dq1 = - (self.c * d_omega_12R0_dq1)
        # Virtual power
        P1 = virtual_power(zer3, M_bushing, q, GP_Rs1)
        # Jacobian virtual power
        P1_q1         = jac_psi_f_3D(zer3, M_bushing, GP_Rs1)
        P1_q1[:, 3:] += virtual_power(zer34,  d_M_q1, q, GP_Rs1)
        P1_dq1        = virtual_power(zer34,  d_M_dq1, q, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.B[ind_q1]                += P1
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        matrices.jac_dq[self.ind_q1_p1] += P1_dq1
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = Bushing_M_1sFix()
        i._copy(self)
        i.ind_c  = self.ind_c
        i.R_0L   = self.R_0L
        i.q0L    = self.q0L

        i.GP_Rs1 = self.GP_Rs1
        i.qs1l1  = self.qs1l1

        i.k      = self.k
        i.c      = self.c

        i.ind_q1_q1 = self.ind_q1_q1
        i.ind_q1_p1 = self.ind_q1_p1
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

        s += ".ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        s += ".ind_q1_p1  = {}\n".format(self.ind_q1_p1)
        return s
