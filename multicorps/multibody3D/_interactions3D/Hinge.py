# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F.RENAUD and A.DEBARBOUILLE
"""

import numpy as np
from .._utils3D import zer3, zer33, zer4, \
    E_quat_minus, quat_plus, quat_minus, \
    position, velocity, rotation, rotation_inv, psi_v_3D, psi_a_3D, \
    jac_psi_f_3D, jac_psi_a_3D
from .._interaction3D import Interaction


class Hinge_1sFix(Interaction):
    """
    An interaction with Hinge behaviour.

    It's an interaction between a frame of a body and a fixe frame.
    The both frames are at the same location and rotations limit to 1 ddl
    If A is atached to the fixed frame and B to the frame on a solid.
    ql is the quaternion for the rotation between the frames and theta the
    rotation angle.
    The kinepatic constrains is given by :
        AB = 0
        ql = [cos(theta), sin(theta), 0, 0]

    Attributes
    ----------
    n_c        : int
        Number of constrans equations
    ind_c      : np.array n_c x 1
        Indexes of this interaction in algebric system equation of multibody.
    tag_S      : list of strings
        Tag of all solid imply in this interaction.
    tag_F      : list of strings
        Tag of all frame imply in this interaction.
        The first frame is linked to the first solid, the second frame to the
        second solid, etc.
    OP_R0      : np.array 3 x 1
        Coordinate of fixed frame in reference frame.
    qs0l0      : np.array 4 x 1
        Quaternion for the rotation of the fixed frame.
    ind_q1     : np.array 8 x 1
        Indexes position of solid imply in diferential system equation of
        multibody.
    ind_dq1    : np.array 8 x 1
        Indexes velocity of solid imply in diferential system equation of
        multibody.
    GP_Rs1     : np.array 3 x 1
        Local coordinate of frame of the solid.
    qs1l1      : np.array 4 x 1
        Quaternion for the local rotation of the frame of the body and the
        reference frame of the body.
    bmgt_2xiw0 : float
        Calculate with baumgarte coeficients xi and w0.
    bmgt_w02   : float
        Calculate with baumgarte coeficients xi and w0.
    """

    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=np.zeros(3), R_R0L=np.zeros((3, 3))):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 5
        self.ind_c = []
        # Initialize some parameters
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Position and quaternion of center of kinematic link
        self.OP_R0 = OP_R0
        self.qs0l0 = rotation_inv(R_R0L)
        # Parameters set by the ._build() method
        self.GP_Rs1      = []
        self.qs1l1       = []

        self.ind_c1_q1 = []
        self.ind_c2_p1 = []
        self.ind_q1_q1 = []

        self.bmgt_2xiw0  = 0
        self.bmgt_w02    = 0

    def _build(self, solids, param, info):
        # Solid initialization
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.qs1l1   = f.p
        self.GP_Rs1  = f.position
        # Indexes initialization
        self.ind_c       = info.n_c + np.arange(0, self.n_c)
        self.ind_q1      = s.ind_q
        self.ind_dq1     = s.ind_dq
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])
        self.ind_c1_q1 = np.ix_(self.ind_c[:3], self.ind_q1[:7])
        self.ind_c2_p1 = np.ix_(self.ind_c[3:], self.ind_q1[3:7])
        # Initialization parameters
        self.bmgt_2xiw0 = param.bmgt._2xiw0
        self.bmgt_w02   = param.bmgt._w02

    def fun(self, t, y, matrices):
        """
        Terms from Hinge_1sFix (kinematic) for ivp solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
            AB = 0
            ql = [cos(theta), sin(theta), 0, 0]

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
        # Vector AB = 0 and qL0*.q1.qL1 = [cos, sin, 0, 0]
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1 = self.ind_q1[:7]
        # Position, velocity of the Solid 1 tag_S
        q1     = y[ind_q1]
        dq1    = y[self.ind_dq1[:7]]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Translations residue :
        # Indexes of translation
        ind_c = self.ind_c[:3]
        # Elongation and derivation terms
        AB   = position(q1, GP_Rs1) - self.OP_R0
        d_AB = velocity(q1, dq1, GP_Rs1)
        # Jacobian of residue term
        C1t = psi_v_3D(q1, GP_Rs1)
        # Acceleration term
        D = psi_a_3D(dq1, GP_Rs1) @ dq1
        # Stabilization term
        W = self.bmgt_2xiw0 * d_AB + self.bmgt_w02 * AB
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c1_q1] = C1t
        matrices.D[ind_c]          = - D - W
        # ---------------------------------------------------------------------
        # Rotations residue :
        # Indexes of rotations
        ind_c = self.ind_c[3:]
        # Jacobian of residue term
        C1r = E_quat_minus(self.qs0l0)[:2, :] @ quat_minus(self.qs1l1)
        # Stabilization term
        W = self.bmgt_2xiw0 * C1r @ dq1[3:] + self.bmgt_w02 * C1r @ q1[3:]
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c2_p1] = C1r
        matrices.D[ind_c]          = - W
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from Hinge_1sFix (kinematic) for the ivp solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
            AB = 0
            ql = [cos(theta), sin(theta), 0, 0]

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
        # Jacobian of AB = 0 and qL0*.q1.qL1 = [cos, sin, 0, 0]
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        # Position, velocity and acceleration of the Solid 1 tag_S
        q1   = y[ind_q1]
        dq1  = y[ind_dq1]
        d2q1 = d2q[ind_q1]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Translations residue :
        # Lagrange multiplier of translations
        ind_c = self.ind_c[:3]
        lamb_  = lamb[ind_c]
        # Jacobian of residue
        C1t  = psi_v_3D(q1, GP_Rs1)
        dg_q = jac_psi_a_3D(dq1, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1] += jac_psi_f_3D(lamb_, zer3.copy(), GP_Rs1)
        matrices.C_q[self.ind_c1_q1]    = jac_psi_a_3D(d2q1, GP_Rs1)
        matrices.D_q[self.ind_c1_q1]    = - self.bmgt_2xiw0 * dg_q - self.bmgt_w02 * C1t
        matrices.D_dq[self.ind_c1_q1 ]  = - self.bmgt_2xiw0 * C1t - 2 * dg_q
        # ---------------------------------------------------------------------
        # Rotations residue :
        # Indexes of rotations
        ind_c = self.ind_c[3:]
        # Jacobian of residue term
        C1r = E_quat_minus(self.qs0l0)[:2, :] @ quat_minus(self.qs1l1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.D_q[self.ind_c2_p1]  = -self.bmgt_w02 * C1r
        matrices.D_dq[self.ind_c2_p1] = -self.bmgt_2xiw0 * C1r
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from Hinge_1sFix (kinematic) for static solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
            AB = 0
            ql = [cos(theta), sin(theta), 0, 0]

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
        # Vector AB = 0 and qL0*.q1.qL1 = [cos, sin, 0, 0]
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1 = self.ind_q1[:7]
        # Position of the Solid 1 tag_S
        q = y[ind_q1]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Translations residue :
        # Lagrange multiplier of translations
        ind_c = self.ind_c[:3]
        lamb_ = lamb[ind_c]
        # Elongation term
        AB = position(q, GP_Rs1) - self.OP_R0
        # Jacobian of residue term
        C1t = psi_v_3D(q, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1] -= jac_psi_f_3D(lamb_, zer3.copy(), GP_Rs1)
        matrices.C[self.ind_c1_q1]      = C1t
        matrices.B[ind_q1]             -= C1t.T @ lamb_
        matrices.D[ind_c]               = AB
        # ---------------------------------------------------------------------
        # Rotations residue :
        # Lagrange multiplier of rotations
        ind_c = self.ind_c[3:]
        lamb_ = lamb[ind_c]
        # Jacobian of residue term
        C1r = E_quat_minus(self.qs0l0)[:2] @ quat_minus(self.qs1l1)
        # Quaternion product
        p0l1 = C1r @ q[3:]
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c2_p1] = C1r
        matrices.B[ind_q1[3:]]    -= C1r.T @ lamb_
        matrices.D[ind_c]          = p0l1
        return matrices

    def newmark(self, t, y, lamb, matrices):
        """
        Terms from Hinge_1sFix (kinematic) for newmark solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
            AB = 0
            ql = [cos(theta), sin(theta), 0, 0]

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
        i = Hinge_1sFix()
        i._copy(self)
        i.ind_c      = self.ind_c
        i.OP_R0      = self.OP_R0
        i.qs0l0      = self.qs0l0
        i.bmgt_2xiw0 = self.bmgt_2xiw0
        i.bmgt_w02   = self.bmgt_w02

        i.GP_Rs1     = self.GP_Rs1
        i.qs1l1      = self.qs1l1

        i.ind_c1_q1 = self.ind_c1_q1
        i.ind_c2_p1 = self.ind_c2_p1
        i.ind_q1_q1 = self.ind_q1_q1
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
        s += ".qs0l0 \t = {}\n".format(self.qs0l0)

        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)
        s += ".qs1l1 \t = {}\n".format(self.qs1l1)

        s += ".ind_c1_q1  = {}\n".format(self.ind_c1_q1)
        s += ".ind_c2_p1  = {}\n".format(self.ind_c2_p1)
        s += ".ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        return s


class Hinge_2s(Interaction):
    """
    An interaction with Hinge behaviour.

    It's an interaction between a frame of distinct bodies.
    The both frames are at the same location and rotations limit to 1 ddl.
    If A is atached to the first body and B the second one.
    ql is the quaternion for the rotation between the frames and theta the
    rotation angle.
    The kinepatic constrains is given by :
        AB = 0
        ql = [cos(theta), sin(theta), 0, 0]

    Attributes
    ----------
    label : string
        Name given to the interaction instance.
    n_c        : int
        Number of constrans equations
    ind_c      : np.array n_c x 1
        Indexes of this interaction in algebric system equation of multibody.
    tag_S      : list of strings
        Tag of all solid imply in this interaction.
    tag_F      : list of strings
        Tag of all frame imply in this interaction.
        The first frame is linked to the first solid, the second frame to the
        second solid, etc.
    dist       : float
        Distance to fixed between the frame imply in the interaction.
    ind_q1     : np.array 8 x 1
        Indexes position of first solid imply in diferential system equation of
        multibody.
    ind_dq1    : np.array 8 x 1
        Indexes velocity of first solid imply in diferential system equation of
        multibody.
    GP_Rs1     : np.array 3 x 1
        Local coordinate of frame of the first solid.
    qs1l1      : np.array 4 x 1
        Quaternion for the local rotation of the frame of the body and the
        reference frame of the body 1.
    ind_q2     : np.array 8 x 1
        Indexes position of second solid imply in diferential system equation
        of multibody.
    ind_dq2    : np.array 8 x 1
        Indexes velocity of second solid imply in diferential system equation
        of multibody.
    GP_Rs2 : np.array 3 x 1
        Local coordinate of frame of the second solid.
    qs2l2      : np.array 4 x 1
        Quaternion for the local rotation of the frame of the body and the
        reference frame of the body 2.
    bmgt_2xiw0 : float
        Calculate with baumgarte coeficients xi and w0.
    bmgt_w02   : float
        Calculate with baumgarte coeficients xi and w0.
    """

    def __init__(self, tag_S=["tag_S1", "tag_S2"],
                 tag_F=["tag_F1", "tag_F2"], OP_R0=zer3.copy()):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 5
        self.ind_c = []
        # Initialize some parameters
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Parameters set by the ._build() method
        self.GP_Rs1  = []
        self.qs1l1   = []

        self.ind_q2  = []
        self.ind_dq2 = []
        self.GP_Rs2  = []
        self.qs2l2   = []

        self.ind_q1_q1 = []
        self.ind_p1_p2 = []
        self.ind_p2_p1 = []
        self.ind_q2_q2 = []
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
        self.qs1l1   = f1.p
        self.GP_Rs1  = f1.position
        # solide 2 initialization
        s2 = solids[self.tag_S[1]]
        f2 = s2.frames[self.tag_F[1]]
        self.qs2l2   = f2.p
        self.GP_Rs2  = f2.position
        # Indexes initialization
        self.ind_c   = info.n_c + np.arange(0, self.n_c)
        self.ind_q1  = s1.ind_q
        self.ind_dq1 = s1.ind_dq
        self.ind_q2  = s2.ind_q
        self.ind_dq2 = s2.ind_dq
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])
        self.ind_p1_p2 = np.ix_(self.ind_q1[3:7], self.ind_q2[3:7])
        self.ind_p2_p1 = np.ix_(self.ind_q2[3:7], self.ind_q1[3:7])
        self.ind_q2_q2 = np.ix_(self.ind_q2[:7], self.ind_q2[:7])
        self.ind_c1_q1 = np.ix_(self.ind_c[:3], self.ind_q1[:7])
        self.ind_c1_q2 = np.ix_(self.ind_c[:3], self.ind_q2[:7])
        self.ind_c2_p1 = np.ix_(self.ind_c[3:], self.ind_q1[3:7])
        self.ind_c2_p2 = np.ix_(self.ind_c[3:], self.ind_q2[3:7])
        # Initialization parameters
        self.bmgt_2xiw0 = param.bmgt._2xiw0
        self.bmgt_w02   = param.bmgt._w02

    def fun(self, t, y, matrices):
        """
        Terms from Hinge_2s (kinematic) for ivp solver.

        If A is atached to the first body and B the second one.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
            AB = 0
            ql = [cos(theta), sin(theta), 0, 0]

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
        # Vector AB = 0 and (q2.qL2)*.q1.qL1 = [cos, sin, 0, 0]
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
        p1  = q1[3:]
        dq1 = y[self.ind_dq1[:7]]
        dp1 = dq1[3:]
        # Solid 2 :
        q2  = y[ind_q2]
        p2  = q2[3:]
        dq2 = y[self.ind_dq2[:7]]
        dp2 = dq2[3:]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Translations residue :
        # Indexes of translations
        ind_c  = self.ind_c[:3]
        # Elongation and derivation terms
        AB   = position(q2, GP_Rs2)      - position(q1, GP_Rs1)
        d_AB = velocity(q2, dq2, GP_Rs2) - velocity(q1, dq1, GP_Rs1)
        # Jacobian of residue terms
        C1t = - psi_v_3D(q1, GP_Rs1)
        C2t =   psi_v_3D(q2, GP_Rs2)
        # Acceleration term
        D =   psi_a_3D(dq2, GP_Rs2) @ dq2 - psi_a_3D(dq1, GP_Rs1) @ dq1
        # Stabilization term
        W = self.bmgt_2xiw0 * d_AB + self.bmgt_w02 * AB
        #----------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c1_q1] = C1t
        matrices.C[self.ind_c1_q2] = C2t
        matrices.D[ind_c]          = - D - W
        # ---------------------------------------------------------------------
        # Rotations residue :
        # Indexes of rotations
        ind_c = self.ind_c[3:]
        # Jacobian of residue terms
        C1r = - E_quat_minus(self.qs2l2)[:2, :] @ quat_plus(p2).T @ quat_minus(self.qs1l1)
        C2r =   E_quat_minus(self.qs1l1)[:2, :] @ quat_plus(p1).T @ quat_minus(self.qs2l2)
        # Acceleration term
        D = 2 * E_quat_minus(self.qs1l1)[:2, :] @ quat_plus(dp1).T @ quat_minus(self.qs2l2) @ dp2
        # Stabilization term
        W = self.bmgt_2xiw0 * (C1r @ dp1 + C2r @ dp2) + self.bmgt_w02 * (C1r @ p1)
        #----------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c2_p1] = C1r
        matrices.C[self.ind_c2_p2] = C2r
        matrices.D[ind_c]          = - D - W
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from Hinge_2s (kinematic) for the ivp solver.

        If A is atached to the first body and B the second one.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
            AB = 0
            ql = [cos(theta), sin(theta), 0, 0]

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
        # Jacobian of AB = 0 and qL0*.q1.qL1 = [cos, sin, 0, 0]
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
        # Solid 1 :
        q1   = y[ind_q1]
        p1   = q1[3:]
        dq1  = y[ind_dq1]
        dp1  = dq1[3:]
        d2q1 = d2q[ind_q1]
        d2p1 = d2q1[3:]
        # Solid 2 :
        q2   = y[ind_q2]
        p2   = q2[3:]
        dq2  = y[ind_dq2]
        dp2  = dq2[3:]
        d2q2 = d2q[ind_q2]
        d2p2 = d2q2[3:]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Translations residue :
        # Lagrange multiplier of translations
        ind_c = self.ind_c[:3]
        lamb_ = lamb[ind_c]
        # Jacobian of residue terms
        C1t   = - psi_v_3D(q1, GP_Rs1)
        C2t   =   psi_v_3D(q2, GP_Rs2)
        dg_q1 = - jac_psi_a_3D(dq1, GP_Rs1)
        dg_q2 =   jac_psi_a_3D(dq2, GP_Rs2)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1]  -= jac_psi_f_3D(lamb_, zer3.copy(), GP_Rs1)
        matrices.jac_q[self.ind_q2_q2]  += jac_psi_f_3D(lamb_, zer3.copy(), GP_Rs2)
        matrices.C_q[self.ind_c1_q1]     = - jac_psi_a_3D(d2q1, GP_Rs1)
        matrices.C_q[self.ind_c1_q2]     =   jac_psi_a_3D(d2q2, GP_Rs2)
        matrices.D_q[self.ind_c1_q1]     = - self.bmgt_2xiw0 * dg_q1 - self.bmgt_w02 * C1t
        matrices.D_q[self.ind_c1_q2]     = - self.bmgt_2xiw0 * dg_q2 - self.bmgt_w02 * C2t
        matrices.D_dq[self.ind_c1_q1]    = - self.bmgt_2xiw0 * C1t - 2 * dg_q1
        matrices.D_dq[self.ind_c1_q2]    = - self.bmgt_2xiw0 * C2t - 2 * dg_q2
        # ---------------------------------------------------------------------
        # Rotations residue :
        # Lagrange multiplier of rotations
        ind_c = self.ind_c[3:]
        lamb_ = lamb[ind_c]
        # Quaternion matrices
        E_m_qs1l1 = E_quat_minus(self.qs1l1)[:2, :]
        E_m_qs2l2 = E_quat_minus(self.qs2l2)[:2, :]
        m_qs1l1   = quat_minus(self.qs1l1)
        m_qs2l2   = quat_minus(self.qs2l2)
        # Jacobian of residue terms
        C1r   = - E_m_qs2l2 @ quat_plus(p2).T @ m_qs1l1
        C2r   =   E_m_qs1l1 @ quat_plus(p1).T @ m_qs2l2
        dg_q1 = - E_m_qs2l2 @ quat_plus(dp2).T @ m_qs1l1
        dg_q2 =   E_m_qs1l1 @ quat_plus(dp1).T @ m_qs2l2
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_p1_p2] -= m_qs1l1.T @ quat_minus(E_m_qs2l2.T @ lamb_)
        matrices.jac_q[self.ind_p2_p1] += m_qs2l2.T @ quat_minus(E_m_qs1l1.T @ lamb_)
        matrices.C_q[self.ind_c2_p1]    = - E_m_qs2l2 @ quat_plus(d2p2).T @ m_qs1l1
        matrices.C_q[self.ind_c2_p2]    =   E_m_qs1l1 @ quat_plus(d2p1).T @ m_qs2l2
        matrices.D_q[self.ind_c2_p1]    = - self.bmgt_2xiw0 * dg_q1 - self.bmgt_w02 * C1r
        matrices.D_q[self.ind_c2_p2]    = - self.bmgt_2xiw0 * dg_q2 - self.bmgt_w02 * C2r
        matrices.D_dq[self.ind_c2_p1]   = - self.bmgt_2xiw0 * C1r - 2 * dg_q1
        matrices.D_dq[self.ind_c2_p2]   = - self.bmgt_2xiw0 * C2r - 2 * dg_q2
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from Hinge_2s (kinematic) for static solver.

        If A is atached to the first body and B the second one.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
            AB = 0
            ql = [cos(theta), sin(theta), 0, 0]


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
        # Vector AB = 0 and (q2.qL2)*.q1.qL1 = [cos, sin, 0, 0]
        # with A the point defined by tag_F in Solid tag_S1
        # with B the point defined by tag_F in Solid tag_S2
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1 = self.ind_q1[:7]
        ind_q2 = self.ind_q2[:7]
        # Position and quaternion of the Solid 1 and 2 tag_S
        # Solid 1 :
        q1 = y[ind_q1]
        p1 = q1[3:]
        # Solid 2 :
        q2 = y[ind_q2]
        p2 = q2[3:]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Translations residue :
        # Lagrange multiplier of translation
        ind_c = self.ind_c[:3]
        lamb_ = lamb[ind_c]
        # Jacobian of residue terms
        C1 = - psi_v_3D(q1, GP_Rs1)
        C2 =   psi_v_3D(q2, GP_Rs2)
        # Elongation term
        AB = position(q2, GP_Rs2) - position(q1, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1] += jac_psi_f_3D(lamb_, zer3.copy(), GP_Rs1)
        matrices.jac_q[self.ind_q2_q2] -= jac_psi_f_3D(lamb_, zer3.copy(), GP_Rs2)
        matrices.C[self.ind_c1_q1]      = C1
        matrices.C[self.ind_c1_q2]      = C2
        matrices.B[ind_q1]             -= C1.T @ lamb_
        matrices.B[ind_q2]             -= C2.T @ lamb_
        matrices.D[ind_c]               = AB
        # ---------------------------------------------------------------------
        # Rotations residue :
        # Lagrange multiplier of rotation
        ind_c     = self.ind_c[3:]
        lamb_     = zer4.copy()
        lamb_[1:3] = lamb[ind_c]
        # Quaternion matrices
        E_m_qs1l1 = E_quat_minus(self.qs1l1)
        E_m_qs2l2 = E_quat_minus(self.qs2l2)
        m_qs1l1   = quat_minus(self.qs1l1)
        m_qs2l2   = quat_minus(self.qs2l2)
        # Jacobian of residue terms
        C1r = - E_m_qs2l2 @ quat_plus(p2).T @ m_qs1l1
        C2r =   E_m_qs1l1 @ quat_plus(p1).T @ m_qs2l2
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_p1_p2] += m_qs1l1.T @ quat_minus(lamb_) @ m_qs2l2
        matrices.jac_q[self.ind_p2_p1] -= m_qs2l2.T @ quat_minus(lamb_) @ m_qs1l1
        matrices.C[self.ind_c2_p1]      = C1r[:2,:]
        matrices.C[self.ind_c2_p2]      = C2r[:2,:]
        matrices.B[ind_q1[3:]]         -= C1r[:2,:].T @ lamb_[1:3]
        matrices.B[ind_q2[3:]]         -= C2r[:2,:].T @ lamb_[1:3]
        matrices.D[ind_c]               = C1r[:2,:] @ p1
        return matrices

    def newmark(self, t, y, lamb, matrices):
        """
        Terms from Hinge_2s (kinematic) for newmark solver.

        If A is atached to the first body and B the second one.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
            AB = 0
            ql = [cos(theta), sin(theta), 0, 0]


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
        i = Hinge_2s()
        i._copy(self)
        i.ind_c      = self.ind_c
        i.bmgt_2xiw0 = self.bmgt_2xiw0
        i.bmgt_w02   = self.bmgt_w02

        i.GP_Rs1     = self.GP_Rs1
        i.qs1l1      = self.qs1l1

        i.ind_q2     = self.ind_q2
        i.ind_dq2    = self.ind_dq2
        i.GP_Rs2     = self.GP_Rs2
        i.qs2l2      = self.qs2l2

        i.ind_q1_q1  = self.ind_q1_q1
        i.ind_p1_p2  = self.ind_p1_p2
        i.ind_p2_p1  = self.ind_p2_p1
        i.ind_q2_q2  = self.ind_q2_q2
        i.ind_c1_q1  = self.ind_c1_q1
        i.ind_c1_q2  = self.ind_c1_q2
        i.ind_c2_p1  = self.ind_c2_p1
        i.ind_c2_p2  = self.ind_c2_p2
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
        s += ".qs1l1 \t = {}\n".format(self.qs1l1)

        s += ".ind_q2 \t = {}\n".format(self.ind_q2)
        s += ".ind_dq2  = {}\n".format(self.ind_dq2)
        s += ".GP_Rs2  = {}\n".format(self.GP_Rs2)
        s += ".qs2l2 \t = {}\n".format(self.qs2l2)

        s += ".ind_q1_q1 \t = {}\n".format(self.ind_q1_q1)
        s += ".ind_p1_p2 \t = {}\n".format(self.ind_p1_p2)
        s += ".ind_p2_p1 \t = {}\n".format(self.ind_p2_p1)
        s += ".ind_q2_q2 \t = {}\n".format(self.ind_q2_q2)
        s += ".ind_c1_q1 \t = {}\n".format(self.ind_c1_q1)
        s += ".ind_c1_q2 \t = {}\n".format(self.ind_c1_q2)
        s += ".ind_c2_p1 \t = {}\n".format(self.ind_c2_p1)
        s += ".ind_c2_p2 \t = {}\n".format(self.ind_c2_p2)
        return s
