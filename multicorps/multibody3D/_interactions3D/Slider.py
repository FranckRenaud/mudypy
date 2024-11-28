# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F.RENAUD and A.DEBARBOUILLE
"""

import numpy as np
from .._utils3D import zer3, zer33, I_3, \
    projection_inv, quat_conjugate, quat_minus, E_quat_plus, E_quat_minus, khi_1, \
    position, velocity, rotation, rotation_inv, psi_v_3D, psi_a_3D, \
    jac_psi_f_3D, jac_psi_a_3D
from .._interaction3D import Interaction


class Slider_1sFix(Interaction):
    """
    An interaction with Slider behaviour.

    It's an interaction between a frame of a body and a fixe frame.
    The both frames are at the same location.
    If A is atached to the fixed frame and B to the frame on a solid.
    The kinepatic constrains is given by :
        AB = x.v
    with x a scalar and v a constante direction

    Attributes
    ----------
    n_c        : int
        number of constrans equations
    ind_c      : np.array n_c x 1
        indexes of this interaction in algebric system equation of multibody
    tag_S      : list of strings
        tag of all solid imply in this interaction
    tag_F      : list of strings
        tag of all frame imply in this interaction
        the first frame is linked to the first solid, the second frame to the
        second solid, etc.
    OP_R0      : np.array 3 x 1
        Coordinate of fixed frame in reference frame
    ind_q1     : np.array 8 x 1
        indexes position of solid imply in diferential system equation of multibody
    ind_dq1    : np.array 8 x 1
        indexes velocity of solid imply in diferential system equation of multibody
    GP_Rs1     : np.array 3 x 1
        Local coordinate of frame of the solid
    bmgt_2xiw0 : float
        calculate with baumgarte coeficients xi and w0
    bmgt_w02   : float
        calculate with baumgarte coeficients xi and w0

    Method
    ------

    """

    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=zer3.copy(), R_R0L=zer33.copy()):
        super().__init__()
        # Number of contraints equations and initialize some parameters
        self.n_c   = 5
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Position of ball center in the galilean frame and it rotation matrix
        self.OP_R0  = OP_R0
        self.qs0l0  = rotation_inv(R_R0L)
        self.xy_R0L = R_R0L[:, :2].T
        # Parameters set by the ._build() method
        self.GP_Rs1 = []
        self.qs1l1  = []

        self.ind_q1_q1 = []
        self.ind_c1_q1 = []
        self.ind_c2_p1 = []
        
        self.bmgt_2xiw0 = 0
        self.bmgt_w02   = 0

    def _build(self, solids, param, info):
        # Solid initialization
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.GP_Rs1  = f.position
        self.qs1l1   = f.p
        # Indexes initialization
        self.ind_c       = info.n_c + np.arange(0, self.n_c)
        self.ind_q1      = s.ind_q
        self.ind_dq1     = s.ind_dq
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])
        self.ind_c1_q1 = np.ix_(self.ind_c[:2], self.ind_q1[:7])
        self.ind_c2_p1 = np.ix_(self.ind_c[2:], self.ind_q1[3:7])
        # Initialization parameters
        self.bmgt_2xiw0 = param.bmgt._2xiw0
        self.bmgt_w02   = param.bmgt._w02

    def fun(self, t, y, matrices):
        """
        Terms from Slider_1sFix (kinematic) for ivp solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        The kinepatic constrains is given by :
            AB = x.v
            ql = 0
        with x a scalar and v a constante direction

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
        # Vector AB = 0
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        # Position, velocity of the Solid 1 tag_S
        q1     = y[ind_q1]
        dq1    = y[ind_dq1]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Translation residue :
        # Indexes of Translation
        ind_c   = self.ind_c[:2].copy()
        # Elongation and derivation terms
        AB   = self.xy_R0L @ (position(q1, GP_Rs1) - self.OP_R0)
        d_AB = self.xy_R0L @ velocity(q1, dq1, GP_Rs1)
        # Jacobian of residue term
        C1 = self.xy_R0L @ psi_v_3D(q1, GP_Rs1)
        # Acceleration term
        D  = self.xy_R0L @ psi_a_3D(dq1, GP_Rs1) @ dq1
        # Stabilization term
        W  = self.bmgt_2xiw0 * d_AB + self.bmgt_w02 * AB
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c1_q1] = C1.copy()
        matrices.D[ind_c]           = - D - W
        # Vector AB = 0 and qL0 - q1.qL1 = 0
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Rotations residue :
        # Indexes of rotations
        ind_c = self.ind_c[2:]
        # Jacobian of residue term
        C1    = quat_minus(self.qs1l1)[1:]
        # Residue and derivation terms
        p0l1  = C1 @ q1[3:] - self.qs0l0[1:]
        dp0l1 = C1 @ dq1[3:]
        # Stabilization term
        W = self.bmgt_2xiw0 * dp0l1 + self.bmgt_w02 * p0l1
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c2_p1] = C1
        matrices.D[ind_c]            = - W
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from Slider_1sFix (kinematic) for the ivp solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        The kinepatic constrains is given by :
            AB = x.v
            ql = 0
        with x a scalar and v a constante direction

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
        y : np.array of 1 x (2.dimension 8.Nomber_of_bodies)
            State vector of the multibody model.
        d2q : np.array of 1 x dimension 8.Nomber_of_bodies
            second derivation of position vector of the multibody model.
        lamb : np.array of dimension 1 x Nomber_of_constrains
            Lagrange Multiplier of constrains equations.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        """
        # Vector AB = 0
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        # Position, velocity, acceleration  and quaternion of the Solid 1 tag_S
        q1   = y[ind_q1]
        dq1  = y[ind_dq1]
        d2q1 = d2q[ind_q1]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Translation residue :
        # Lagrange multiplier of this interaction
        ind_c   = self.ind_c[:2].copy()
        lamb_ = lamb[ind_c]
        # Jacobian of residue terms
        C1t   = self.xy_R0L @ psi_v_3D(q1, GP_Rs1)
        dg_q = self.xy_R0L @ jac_psi_a_3D(dq1, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1] = jac_psi_f_3D(self.xy_R0L.T @ lamb_, zer3.copy(), GP_Rs1)
        matrices.C_q[self.ind_c1_q1]  = self.xy_R0L @ jac_psi_a_3D(d2q1, GP_Rs1)
        matrices.D_q[self.ind_c1_q1]  = - self.bmgt_2xiw0 * dg_q - self.bmgt_w02 * C1t
        matrices.D_dq[self.ind_c1_q1] = - self.bmgt_2xiw0 * C1t - 2 * dg_q
        # ---------------------------------------------------------------------
        # Rotations residue :
        # Indexes of rotations
        ind_c = self.ind_c[2:]
        # Jacobian of residue term
        C1r = quat_minus(self.qs1l1)[1:]
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.D_q[self.ind_c2_p1]  = -self.bmgt_w02 * C1r
        matrices.D_dq[self.ind_c2_p1] = -self.bmgt_2xiw0 * C1r
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from Slider_1sFix (kinematic) for static solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        The kinepatic constrains is given by :
            AB = x.v
            ql = 0
        with x a scalar and v a constante direction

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

        # Vector AB = 0
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1 = self.ind_q1[:7]
        ind_c  = self.ind_c
        # Position and quaternion of the Solid 1 tag_S
        q1     = y[ind_q1]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Translation residue :
        # Lagrange multiplier of this interaction
        ind_c   = self.ind_c[:2].copy()
        lamb_ = lamb[ind_c]
        # Elongation term
        AB = self.xy_R0L @ (position(q1, GP_Rs1) - self.OP_R0)
        # Jacobian of residue term
        Ca = self.xy_R0L @ psi_v_3D(q1, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1] -= jac_psi_f_3D(self.xy_R0L.T @ lamb_, zer3.copy(), GP_Rs1)
        matrices.C[self.ind_c1_q1]       = Ca
        matrices.B[ind_q1]               -= Ca.T @ lamb_
        matrices.D[ind_c]                 = AB
        # ---------------------------------------------------------------------
        # Rotations residue :
        # Lagrange multiplier of rotations
        ind_c = self.ind_c[2:]
        lamb_ = lamb[ind_c]
        # Jacobian of residue terms
        C1   = quat_minus(self.qs1l1)[1:]
        p0l1 = C1 @ q1[3:] - self.qs0l0[1:]
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c2_p1]  = C1
        matrices.B[ind_q1[3:]]       -= C1.T @ lamb_
        matrices.D[ind_c]             = p0l1
        return matrices

    def newmark(self, t, y, lamb, matrices):
        """
        Terms from Slider_1sFix (kinematic) for newmark solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        The kinepatic constrains is given by :
            AB = x.v
            ql = 0
        with x a scalar and v a constante direction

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

        return self.static(y, lamb, matrices)

    def draw(self):
        pass

    def copy(self):
        """
        Create a copy of the instance of this interaction.

        Returns
        -------
        i : _interraction object
            Description of relation (kinematic or dynamic pair) between solids
            or solid and ground.
        """

        i = Slider_1sFix()
        i._copy(self)
        i.ind_c      = self.ind_c
        i.bmgt_2xiw0 = self.bmgt_2xiw0
        i.bmgt_w02   = self.bmgt_w02

        i.OP_R0      = self.OP_R0
        i.xy_R0L     = self.xy_R0L
        i.qs0l0      = self.qs0l0

        i.GP_Rs1     = self.GP_Rs1
        i.qs1l1      = self.qs1l1

        i.ind_q1_q1 = self.ind_q1_q1
        i.ind_c1_q1 = self.ind_c1_q1
        i.ind_c2_p1 = self.ind_c2_p1
        return i

    def __repr__(self):
        """
        Expression returned after print(self).

        Returns
        -------
        s : string

        """

        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)
        s += ".bmgt_2xiw0 \t = {}\n".format(self.bmgt_2xiw0)
        s += ".bmgt_w02  = {}\n".format(self.bmgt_w02)
        s += ".OP_R0 \t = {}\n".format(self.OP_R0)
        s += ".xy_R0L \t = {}\n".format(self.xy_R0L)
        s += ".qs0l0 \t = {}\n".format(self.qs0l0)
        
        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)
        s += ".qs1l1  = {}\n".format(self.qs1l1)

        s += ".ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        s += ".ind_c1_q1  = {}\n".format(self.ind_c1_q1)
        s += ".ind_c2_p1  = {}\n".format(self.ind_c2_p1)
        return s





class Slider_2s(Interaction):
    """
    An interaction with Embedding behaviour.
    It's an interaction between a frame of distinct bodies.
    The both frames are at the same location and rotations are locked.
    If A is atached to the first body and B the second one.
    The kinepatic constrains is given by :
        AB = x.v
    with x a scalar and v a constante direction in the solid 1

    Attributes
    ----------
    label : string
        Name given to the interaction instance
    n_c        : int
        number of constrans equations
    ind_c      : np.array n_c x 1
        Indexes of this interaction in algebric system equation of multibody
    tag_S      : list of strings
        Tag of all solid imply in this interaction
    tag_F      : list of strings
        Tag of all frame imply in this interaction
        The first frame is linked to the first solid, the second frame to the
        second solid, etc.
    ind_q1     : np.array 8 x 1
        Indexes position of first solid imply in diferential system equation of multibody
    ind_dq1    : np.array 8 x 1
        Indexes velocity of first solid imply in diferential system equation of multibody
    GP_Rs1     : np.array 3 x 1
        Local coordinate of frame of the first solid
    ind_q2     : np.array 8 x 1
        Indexes position of second solid imply in diferential system equation of multibody
    ind_dq2    : np.array 8 x 1
        Indexes velocity of second solid imply in diferential system equation of multibody
    GP_Rs2     : np.array 3 x 1
        Local coordinate of frame of the second solid
    bmgt_2xiw0 : float
        Calculate with baumgarte coeficients xi and w0
    bmgt_w02   : float
        Calculate with baumgarte coeficients xi and w0
    """

    def __init__(self, tag_S=["tag_S1", "tag_S2"], tag_F=["tag_F1", "tag_F2"], OP_R0=zer3.copy()):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 5
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Parameters set by the ._build() method
        self.GP_Rs1  = []
        self.xy_R1L  = []
        self.qs1l1   = []

        self.ind_q2  = []
        self.ind_dq2 = []
        self.GP_Rs2  = []
        self.qs2l2   = []

        self.ind_q1_q1 = []
        self.ind_x1_p1 = []
        self.ind_p1_x1 = []
        self.ind_p1_q2 = []
        self.ind_q2_q2 = []
        self.ind_q2_p1 = []
        self.ind_c1_q1 = []
        self.ind_c1_q2 = []
        self.ind_c2_p1 = []
        self.ind_c2_p2 = []

        self.bmgt_2xiw0 = 0
        self.bmgt_w02   = 0

    def _build(self, solids, param, info):
        # solide 1 initialization
        s1 = solids[self.tag_S[0]]
        f1 = s1.frames[self.tag_F[0]]
        self.GP_Rs1  = f1.position
        self.xy_R1L  = rotation(f1.p)[:, :2].T
        self.qs1l1   = f1.p
        # solide 2 initialization
        s2 = solids[self.tag_S[1]]
        f2 = s2.frames[self.tag_F[1]]
        self.GP_Rs2  = f2.position
        self.qs2l2   = f2.p
        # Indexes initialization
        self.ind_c   = info.n_c + np.arange(0, self.n_c)
        self.ind_q1  = s1.ind_q
        self.ind_dq1 = s1.ind_dq
        self.ind_q2  = s2.ind_q
        self.ind_dq2 = s2.ind_dq
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])
        self.ind_x1_p1 = np.ix_(self.ind_q1[:3], self.ind_q1[3:7])
        self.ind_p1_x1 = np.ix_(self.ind_q1[3:7], self.ind_q1[:3])
        self.ind_p1_q2 = np.ix_(self.ind_q1[3:7], self.ind_q2[:7])
        self.ind_q2_q2 = np.ix_(self.ind_q2[:7], self.ind_q2[:7])
        self.ind_q2_p1 = np.ix_(self.ind_q2[:7], self.ind_q1[3:7])
        self.ind_c1_q1 = np.ix_(self.ind_c[:2], self.ind_q1[:7])
        self.ind_c1_q2 = np.ix_(self.ind_c[:2], self.ind_q2[:7])
        self.ind_c2_p1 = np.ix_(self.ind_c[2:], self.ind_q1[3:7])
        self.ind_c2_p2 = np.ix_(self.ind_c[2:], self.ind_q2[3:7])
        # Initialization parameters
        self.bmgt_2xiw0 = param.bmgt._2xiw0
        self.bmgt_w02   = param.bmgt._w02

    def fun(self, t, y, matrices):
        """
        Terms from Slider_2s (kinematic) for ivp solver.

        If A is atached to the first body and B the second one.
        The kinepatic constrains is given by :
            AB = x.v
            ql = 0
        with x a scalar and v a constante direction in the solid 1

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

        # Vector AB = 0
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
        q1     = y[ind_q1]
        dq1    = y[ind_dq1]
        p1     = q1[3:]
        q1_et  = projection_inv(I_3) @ q1
        p1_et  = quat_conjugate(p1)
        dp1_et = quat_conjugate(dq1[3:])
        q2     = y[ind_q2]
        dq2    = y[ind_dq2]
        dp2    = dq2[3:]

        R10    = E_quat_plus(p1) @ E_quat_minus(p1).T
        A      = R10 + (p1 @ p1 - 1) * I_3

        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Translations residue :
        # Indexes of translations
        ind_c  = self.ind_c[:2].copy()
        # Elongation and derivation terms
        GaB    = position(q2, GP_Rs2) - q1[:3]
        d_GaB  = velocity(q2, dq2, GP_Rs2) - dq1[:3]
        d2_GaB = khi_1(dp2, GP_Rs2) @ dp2
        AB_L   = self.xy_R1L @ (0.5 * khi_1(p1_et, GaB) @ p1_et - GaB - GP_Rs1)
        d_AB_L = self.xy_R1L @ (khi_1(p1_et, GaB) @ dp1_et
                                + 0.5 * khi_1(p1_et, d_GaB) @ p1_et - d_GaB)
        # Jacobian of residue terms
        C1  = self.xy_R1L @ psi_v_3D(q1_et, GaB) @ projection_inv(-A)
        C2  = self.xy_R1L @ A.T @ (psi_v_3D(q2,  GP_Rs2))
        # Acceleration term
        D  = self.xy_R1L @ (khi_1(dp1_et, GaB) @ dp1_et - d2_GaB
                                + 2 * khi_1(p1_et, d_GaB) @ dp1_et + 0.5 * khi_1(p1_et, d2_GaB) @ p1_et)
        # Stabilization term
        W  = self.bmgt_2xiw0 * d_AB_L + self.bmgt_w02 * AB_L
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c1_q1] = C1
        matrices.C[self.ind_c1_q2] = C2
        matrices.D[ind_c]           = - D - W
        # ---------------------------------------------------------------------
        # Rotations residue :
        # Indexes of rotations
        ind_c = self.ind_c[2:]
        # Jacobian of residue terms
        C1 = - quat_minus(self.qs1l1)[1:, :]
        C2 =   quat_minus(self.qs2l2)[1:, :]
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c2_p1] = C1
        matrices.C[self.ind_c2_p2] = C2
        matrices.D[ind_c]            = - self.bmgt_2xiw0 * (C2 @ dq2[3:] + C1 @ dq1[3:]) \
                                       - self.bmgt_w02   * (C2 @ q2[3:]  + C1 @ q1[3:])
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from Slider_2s (kinematic) for the ivp solver.

        If A is atached to the first body and B the second one.
        The kinepatic constrains is given by :
            AB = x.v
            ql = 0
        with x a scalar and v a constante direction in the solid 1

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
        y : np.array of 1 x (2.dimension 8.Nomber_of_bodies)
            State vector of the multibody model.
        d2q : np.array of 1 x dimension 8.Nomber_of_bodies
            second derivation of position vector of the multibody model.
        lamb : np.array of dimension 1 x Nomber_of_constrains
            Lagrange Multiplier of constrains equations.
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.

        Returns
        -------
        matrices : structure of matrix and vectors
            Contain the matrix and vectors used to define multibody model.
        """

        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S1
        # with B the point defined by tag_F in Solid tag_S2
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Position, velocity, acceleration and quaternion of the Solid 1 and 2 tag_S
        q1     = y[ind_q1]
        dq1    = y[ind_dq1]
        d2q1   = d2q[ind_q1]
        p1     = q1[3:]
        dp1    = dq1[3:]
        d2p1   = d2q1[3:]
        Mat_et = projection_inv(I_3)
        q1_et  = Mat_et @ q1
        p1_et  = q1_et[3:]
        dq1_et = Mat_et @ dq1
        d2q1_et = Mat_et @ d2q1
        q2     = y[ind_q2]
        dq2    = y[ind_dq2]
        d2q2   = d2q[ind_q2]
        dp2    = dq2[3:]

        R10    =     E_quat_plus(p1) @ E_quat_minus(p1).T
        dR10   = 2 * E_quat_plus(p1) @ E_quat_minus(dp1).T
        ddR10  = 2 * E_quat_plus(dp1) @ E_quat_minus(dp1).T
        d2R10  = 2 * E_quat_plus(d2p1) @ E_quat_minus(p1).T
        A      = R10   +     (p1  @ p1 - 1) * I_3
        B      = dR10  + 2 * (p1  @ dp1   ) * I_3
        C      = ddR10 + 2 * (dp1 @ dp1   ) * I_3
        D      = d2R10 + 2 * (d2p1 @ p1   ) * I_3
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # Elongation and derivation terms
        GaB    = position(q2, GP_Rs2) - q1[:3]
        d_GaB  = velocity(q2, dq2, GP_Rs2) - dq1[:3]
        d2_GaB = khi_1(dp2, GP_Rs2) @ dp2
        # Jacobian of Elongation and derivation terms
        d_AB_q2   = psi_v_3D(q2, GP_Rs2)
        d_d2AB_q2 = jac_psi_a_3D(d2q2, GP_Rs2)
        d_GaB_q1  = psi_v_3D(q1_et, GaB)
        d_dGaB_q1 = psi_v_3D(dq1_et, GaB)
        # ---------------------------------------------------------------------
        # Residue :
        # Lagrange multiplier of this interaction
        ind_c = self.ind_c[:2].copy()
        lamb_ = self.xy_R1L.T @ lamb[ind_c]
        prj_lamb = khi_1(p1, lamb_)
        # Jacobian of residue terms
        C1    = self.xy_R1L @ d_GaB_q1 @ projection_inv(-A)
        C2    = self.xy_R1L @ A.T @ d_AB_q2
        dg_q1 = self.xy_R1L @ (d_dGaB_q1
                                  + jac_psi_a_3D(q1_et,  d_GaB)) @ projection_inv(-B)
        dg_q2 = self.xy_R1L @ (A.T @ jac_psi_a_3D(dq2, GP_Rs2)
                                  + B.T @ d_AB_q2)
        d2g_q1 = self.xy_R1L @ (psi_v_3D(2 * dq1_et, d_GaB) + jac_psi_a_3D(q1_et,  d2_GaB)) @ projection_inv(-C)
        d2g_q2 = self.xy_R1L @ (C.T @ d_AB_q2 + B.T @ jac_psi_a_3D(2 * dq2, GP_Rs2))
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1] += Mat_et @ jac_psi_f_3D(lamb_, zer3.copy(), GaB) @ Mat_et
        matrices.jac_q[self.ind_x1_p1] -= prj_lamb
        matrices.jac_q[self.ind_p1_x1] -= prj_lamb.T
        matrices.jac_q[self.ind_p1_q2] += prj_lamb.T @ d_AB_q2
        matrices.jac_q[self.ind_q2_q2] += jac_psi_f_3D(A @ lamb_, zer3.copy(), GP_Rs2)
        matrices.jac_q[self.ind_q2_p1] += d_AB_q2.T @ prj_lamb
        matrices.C_q[self.ind_c1_q1]   = self.xy_R1L @ (- psi_v_3D(q1_et, d2q1[:3])
                                                          + jac_psi_a_3D(d2q1_et, GaB)
                                                          + jac_psi_a_3D(q1_et, d_AB_q2 @ d2q2)) @ projection_inv(D)
        matrices.C_q[self.ind_c1_q2]   = self.xy_R1L @ (A.T @ d_d2AB_q2 + D.T @ d_AB_q2)
        matrices.D_q[self.ind_c1_q1]   = - d2g_q1 - self.bmgt_2xiw0 * dg_q1 - self.bmgt_w02 * C1
        matrices.D_q[self.ind_c1_q2]   = - d2g_q2 - self.bmgt_2xiw0 * dg_q2 - self.bmgt_w02 * C2
        matrices.D_dq[self.ind_c1_q1]  = - 2 * dg_q1 - self.bmgt_2xiw0 * C1
        matrices.D_dq[self.ind_c1_q2]  = - 2 * dg_q2 - self.bmgt_2xiw0 * C2
        # ---------------------------------------------------------------------
        # Rotations residue :
        # Indexes of rotations
        ind_c = self.ind_c[2:]
        # Jacobian of residue terms
        C1r = - quat_minus(self.qs1l1)[1:, :]
        C2r =   quat_minus(self.qs2l2)[1:, :]
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.D_q[self.ind_c2_p1]  = - self.bmgt_w02 * C1r
        matrices.D_q[self.ind_c2_p2]  = - self.bmgt_w02 * C2r
        matrices.D_dq[self.ind_c2_p1] = - self.bmgt_2xiw0 * C1r
        matrices.D_dq[self.ind_c2_p2] = - self.bmgt_2xiw0 * C2r
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from Slider_2s (kinematic) for static solver.

        If A is atached to the first body and B the second one.
        The kinepatic constrains is given by :
            AB = x.v
            ql = 0
        with x a scalar and v a constante direction in the solid 1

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

        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S1
        # with B the point defined by tag_F in Solid tag_S2
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        # Position, velocity, acceleration and quaternion of the Solid 1 and 2 tag_S
        q1     = y[ind_q1]
        p1     = q1[3:]
        Mat_et = projection_inv(I_3)
        q1_et  = Mat_et @ q1
        p1_et  = q1_et[3:]
        q2     = y[ind_q2]
        p2     = q2[3:]

        R10    =     E_quat_plus(p1) @ E_quat_minus(p1).T
        A      = R10   +     (p1  @ p1 - 1) * I_3
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # Elongation and derivation terms
        GaB    = position(q2, GP_Rs2) - q1[:3]
        AB_L   = self.xy_R1L @ (0.5 * khi_1(p1_et, GaB) @ p1_et - GaB - GP_Rs1)
        # Jacobian of Elongation and derivation terms
        d_AB_q2   = psi_v_3D(q2, GP_Rs2)
        d_GaB_q1  = psi_v_3D(q1_et, GaB)
        # ---------------------------------------------------------------------
        # Translations residue :
        # Lagrange multiplier of translation
        ind_c = self.ind_c[:2].copy()
        lamb_ = lamb[ind_c]
        proj_lamb = self.xy_R1L.T @ lamb_
        prj_lamb = khi_1(p1, proj_lamb)
        # Jacobian of residue terms
        C1    = self.xy_R1L @ d_GaB_q1 @ projection_inv(-A)
        C2    = self.xy_R1L @ A.T @ d_AB_q2
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1] -= Mat_et @ jac_psi_f_3D(proj_lamb, zer3.copy(), GaB) @ Mat_et
        matrices.jac_q[self.ind_x1_p1] += prj_lamb
        matrices.jac_q[self.ind_p1_x1] += prj_lamb.T
        matrices.jac_q[self.ind_p1_q2] -= prj_lamb.T @ d_AB_q2
        matrices.jac_q[self.ind_q2_q2] -= jac_psi_f_3D(A @ proj_lamb, zer3.copy(), GP_Rs2)
        matrices.jac_q[self.ind_q2_p1] -= d_AB_q2.T @ prj_lamb
        matrices.B[ind_q1]                = - C1.T @ lamb_
        matrices.B[ind_q2]                = - C1.T @ lamb_
        matrices.C[self.ind_c1_q1]       = C1
        matrices.C[self.ind_c1_q2]       = C2
        matrices.D[ind_c]                 = AB_L
        # ---------------------------------------------------------------------
        # Translations residue :
        # Lagrange multiplier of rotations
        ind_c = self.ind_c[2:]
        lamb_ = lamb[ind_c]
        # Jacobian of residue terms
        Ca = - quat_minus(self.qs1l1)
        Cb =   quat_minus(self.qs2l2)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c2_p1] = Ca[1:]
        matrices.C[self.ind_c2_p2] = Cb[1:]
        matrices.B[ind_q1[3:]]      -= Ca[1:].T @ lamb_
        matrices.B[ind_q2[3:]]      -= Cb[1:].T @ lamb_
        matrices.D[ind_c]            = Cb[1:,:] @ p2 + Ca[1:,:] @ p1
        return matrices

    def newmark(self, t, y, lamb, matrices):
        """
        Terms from Slider_2s (kinematic) for newmark solver.

        If A is atached to the first body and B the second one.
        The kinepatic constrains is given by :
            AB = x.v
            ql = 0
        with x a scalar and v a constante direction in the solid 1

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

        return self.static(y, lamb, matrices)

    def draw(self):
        pass

    def copy(self):
        """
        Create a copy of the instance of this interaction.

        Returns
        -------
        i : _interraction object
            Description of relation (kinematic or dynamic pair) between solids
            or solid and ground.

        """

        i = Slider_2s()
        i._copy(self)
        i.ind_c      = self.ind_c
        i.bmgt_2xiw0 = self.bmgt_2xiw0
        i.bmgt_w02   = self.bmgt_w02

        i.GP_Rs1     = self.GP_Rs1
        i.xy_R1L     = self.xy_R1L
        i.qs1l1      = self.qs1l1

        i.ind_q2     = self.ind_q2
        i.ind_dq2    = self.ind_dq2
        i.GP_Rs2     = self.GP_Rs2
        i.qs2l2      = self.qs2l2

        i.ind_q1_q1 = self.ind_q1_q1
        i.ind_x1_p1 = self.ind_x1_p1
        i.ind_p1_x1 = self.ind_p1_x1
        i.ind_p1_q2 = self.ind_p1_q2
        i.ind_q2_q2 = self.ind_q2_q2
        i.ind_q2_p1 = self.ind_q2_p1
        i.ind_c1_q1 = self.ind_c1_q1
        i.ind_c1_q2 = self.ind_c1_q2
        i.ind_c2_p1 = self.ind_c2_p1
        i.ind_c2_p2 = self.ind_c2_p2
        return i

    def __repr__(self):
        """
        Expression returned after print(self).

        Returns
        -------
        s : string

        """

        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)
        s += ".bmgt_2xiw0 \t = {}\n".format(self.bmgt_2xiw0)
        s += ".bmgt_w02  = {}\n".format(self.bmgt_w02)

        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)
        s += ".xy_R1L  = {}\n".format(self.xy_R1L)
        s += ".qs1l1  = {}\n".format(self.qs1l1)

        s += ".ind_q2 \t = {}\n".format(self.ind_q2)
        s += ".ind_dq2  = {}\n".format(self.ind_dq2)
        s += ".GP_Rs2  = {}\n".format(self.GP_Rs2)
        s += ".qs2l2  = {}\n".format(self.qs2l2)

        s += ".ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        s += ".ind_x1_p1  = {}\n".format(self.ind_x1_p1)
        s += ".ind_p1_x1  = {}\n".format(self.ind_p1_x1)
        s += ".ind_p1_q2  = {}\n".format(self.ind_p1_q2)
        s += ".ind_q2_q2  = {}\n".format(self.ind_q2_q2)
        s += ".ind_q2_p1  = {}\n".format(self.ind_q2_p1)
        s += ".ind_c1_q1  = {}\n".format(self.ind_c1_q1)
        s += ".ind_c1_q2  = {}\n".format(self.ind_c1_q2)
        s += ".ind_c2_p1  = {}\n".format(self.ind_c2_p1)
        s += ".ind_c2_p2  = {}\n".format(self.ind_c2_p2)
        return s


