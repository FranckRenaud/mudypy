# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F.RENAUD and A.DEBARBOUILLE
"""

import numpy as np
from .._utils3D import zer3, \
    khi_1, \
    velocity, position, psi_v_3D, psi_a_3D,  \
    jac_psi_f_3D, jac_psi_a_3D
from .._interaction3D import Interaction


class Spherical_1sFix(Interaction):
    """
    An interaction with sherical behaviour.
    It's an interaction between a frame of a body and a fixe frame.
    The both frames are at the same location.
    If A is atached to the fixed frame and B to the frame on a solid.
    The kinepatic constrains is given by :
        AB = 0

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
    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=np.zeros(3)):
        super().__init__()
        # Number of contraints equations and initialize some parameters
        self.n_c   = 3
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Position of ball center in the galilean frame
        self.OP_R0 = OP_R0
        # Parameters set by the ._build() method
        self.GP_Rs1 = []

        self.ind_q1_q1 = []
        self.ind_c_q1  = []
        
        self.bmgt_2xiw0 = 0
        self.bmgt_w02   = 0

    def _build(self, solids, param, info):
        # Solid initialization
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.GP_Rs1  = f.position
        # Indexes initialization
        self.ind_c     = info.n_c + np.arange(0, self.n_c)
        self.ind_q1    = s.ind_q
        self.ind_dq1   = s.ind_dq
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])
        self.ind_c_q1  = np.ix_(self.ind_c, self.ind_q1[:7])
        # Initialization parameters
        self.bmgt_2xiw0 = param.bmgt._2xiw0
        self.bmgt_w02   = param.bmgt._w02

    def fun(self, t, y, matrices):
        """
        Terms from Spherical_1sFix (kinematic) for ivp solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        The kinepatic constrains is given by :
            AB = 0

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
        ind_c   = self.ind_c
        # Position, velocity of the Solid 1 tag_S
        q1     = y[ind_q1]
        dq1    = y[ind_dq1]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Residue :
        # Elongation and derivation terms
        AB   =  position(q1, GP_Rs1) - self.OP_R0
        d_AB =  velocity(q1, dq1, GP_Rs1)
        # Jacobian of residue term
        C1 = psi_v_3D(q1, GP_Rs1)
        # Acceleration term
        D  = psi_a_3D(dq1, GP_Rs1) @ dq1
        # Stabilization term
        W    = self.bmgt_2xiw0 * d_AB + self.bmgt_w02 * AB
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c_q1] = C1
        matrices.D[ind_c]         = - D - W
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from Spherical_1sFix (kinematic) for the ivp solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        The kinepatic constrains is given by :
            AB = 0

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
        ind_c   = self.ind_c
        # Position, velocity, acceleration  and quaternion of the Solid 1 tag_S
        q1   = y[ind_q1]
        dq1  = y[ind_dq1]
        d2q1 = d2q[ind_q1]
        # ---------------------------------------------------------------------
        # Residue :
        # Lagrange multiplier of this interaction
        lamb_ = lamb[ind_c]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # Jacobian of residue terms
        C1   = psi_v_3D(q1, GP_Rs1)
        dg_q = jac_psi_a_3D(dq1, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1] = jac_psi_f_3D(lamb_, zer3.copy(), GP_Rs1)
        matrices.C_q[self.ind_c_q1]    = jac_psi_a_3D(d2q1, GP_Rs1)
        matrices.D_q[self.ind_c_q1]    = - self.bmgt_2xiw0 * dg_q - self.bmgt_w02 * C1
        matrices.D_dq[self.ind_c_q1]   = - self.bmgt_2xiw0 * C1 - 2 * dg_q
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from Spherical_1sFix (kinematic) for static solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        The kinepatic constrains is given by :
            AB = 0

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
        q     = y[ind_q1]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Residue :
        # Lagrange multiplier of this interaction
        lamb_ = lamb[ind_c]
        # Elongation term
        AB = position(q, GP_Rs1) - self.OP_R0
        # Jacobian of residue term
        Ca = psi_v_3D(q, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1] -= jac_psi_f_3D(lamb_, zer3.copy(), GP_Rs1)
        matrices.C[self.ind_c_q1]       = Ca
        matrices.B[ind_q1]             -= Ca.T @ lamb_
        matrices.D[ind_c]               = AB
        return matrices

    def newmark(self, t, y, lamb, matrices):
        """
        Terms from Spherical_1sFix (kinematic) for newmark solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        The kinepatic constrains is given by :
            AB = 0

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
        i = Spherical_1sFix()
        i._copy(self)
        i.ind_c      = self.ind_c
        i.OP_R0      = self.OP_R0
        i.bmgt_2xiw0 = self.bmgt_2xiw0
        i.bmgt_w02   = self.bmgt_w02

        i.GP_Rs1     = self.GP_Rs1

        i.ind_q1_q1 = self.ind_q1_q1
        i.ind_c_q1  = self.ind_c_q1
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
        
        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)

        s += ".ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        s += ".ind_c_q1  = {}\n".format(self.ind_c_q1)
        return s





class Spherical_2s(Interaction):
    """
    An interaction with Embedding behaviour.
    It's an interaction between a frame of distinct bodies.
    The both frames are at the same location and rotations are locked.
    If A is atached to the first body and B the second one.
    The kinepatic constrains is given by :
        AB = 0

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
        self.n_c   = 3
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Parameters set by the ._build() method
        self.GP_Rs1  = []

        self.ind_q2  = []
        self.ind_dq2 = []
        self.GP_Rs2  = []

        self.ind_q1_q1 = []
        self.ind_q2_q2 = []
        self.ind_c_q1 = []
        self.ind_c_q2 = []

        self.bmgt_2xiw0 = 0
        self.bmgt_w02   = 0

    def _build(self, solids, param, info):
        # solide 1 initialization
        s1 = solids[self.tag_S[0]]
        f1 = s1.frames[self.tag_F[0]]
        self.GP_Rs1  = f1.position
        # solide 2 initialization
        s2 = solids[self.tag_S[1]]
        f2 = s2.frames[self.tag_F[1]]
        self.GP_Rs2  = f2.position
        # Indexes initialization
        self.ind_c     = info.n_c + np.arange(0, self.n_c)
        self.ind_q1    = s1.ind_q
        self.ind_dq1   = s1.ind_dq
        self.ind_q2    = s2.ind_q
        self.ind_dq2   = s2.ind_dq
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])
        self.ind_q2_q2 = np.ix_(self.ind_q2[:7], self.ind_q2[:7])
        self.ind_c_q1  = np.ix_(self.ind_c, self.ind_q1[:7])
        self.ind_c_q2  = np.ix_(self.ind_c, self.ind_q2[:7])
        # Initialization parameters
        self.bmgt_2xiw0 = param.bmgt._2xiw0
        self.bmgt_w02   = param.bmgt._w02

    def fun(self, t, y, matrices):
        """
        Terms from Spherical_2s (kinematic) for ivp solver.

        If A is atached to the first body and B the second one.
        The kinepatic constrains is given by :
            AB = 0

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
        ind_c   = self.ind_c
        # Position, velocity and quaternion of the Solid 1 and 2 tag_S
        q1  = y[ind_q1]
        dq1 = y[ind_dq1]
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Residue :
        # Elongation and derivation terms
        AB   =  position(q2, GP_Rs2)      -  position(q1, GP_Rs1)
        d_AB =  velocity(q2, dq2, GP_Rs2) -  velocity(q1, dq1, GP_Rs1)
        # Jacobian of residue terms
        C1 = - psi_v_3D(q1, GP_Rs1)
        C2 =   psi_v_3D(q2, GP_Rs2)
        # Acceleration term
        D  = psi_a_3D(dq2, GP_Rs2) @ dq2 - psi_a_3D(dq1, GP_Rs1) @ dq1
        # Stabilization term
        W  = self.bmgt_2xiw0 * d_AB + self.bmgt_w02 * AB
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c_q1] = C1
        matrices.C[self.ind_c_q2] = C2
        matrices.D[ind_c]         = - D - W
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from Spherical_2s (kinematic) for the ivp solver.

        If A is atached to the first body and B the second one.
        The kinepatic constrains is given by :
            AB = 0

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
        ind_c   = self.ind_c
        # Position, velocity, acceleration and quaternion of the Solid 1 and 2 tag_S
        q1   = y[ind_q1]
        dq1  = y[ind_dq1]
        d2q1 = d2q[ind_q1]
        q2   = y[ind_q2]
        dq2  = y[ind_dq2]
        d2q2 = d2q[ind_q2]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Residue :
        # Lagrange multiplier of this interaction
        lamb_ = lamb[ind_c]
        # Jacobian of residue terms
        C1    = - psi_v_3D(q1, GP_Rs1)
        C2    =   psi_v_3D(q2, GP_Rs2)
        dg_q1 = - jac_psi_a_3D(dq1, GP_Rs1)
        dg_q2 =   jac_psi_a_3D(dq2, GP_Rs2)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1] -= jac_psi_f_3D(lamb_, zer3.copy(), GP_Rs1)
        matrices.jac_q[self.ind_q2_q2] += jac_psi_f_3D(lamb_, zer3.copy(), GP_Rs2)
        matrices.C_q[self.ind_c_q1]     = - jac_psi_a_3D(d2q1, GP_Rs1)
        matrices.C_q[self.ind_c_q2]     =   jac_psi_a_3D(d2q2, GP_Rs2)
        matrices.D_q[self.ind_c_q1]     = - self.bmgt_2xiw0 * dg_q1 - self.bmgt_w02 * C1
        matrices.D_q[self.ind_c_q2]     = - self.bmgt_2xiw0 * dg_q2 - self.bmgt_w02 * C2
        matrices.D_dq[self.ind_c_q1]    = - 2 * dg_q1 - self.bmgt_2xiw0 * C1
        matrices.D_dq[self.ind_c_q2]    = - 2 * dg_q2 - self.bmgt_2xiw0 * C2
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from Spherical_2s (kinematic) for static solver.

        If A is atached to the first body and B the second one.
        The kinepatic constrains is given by :
            AB = 0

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
        ind_q1 = self.ind_q1[:7]
        ind_q2 = self.ind_q2[:7]
        ind_c  = self.ind_c
        # Position and quaternion of the Solid 1 and 2 tag_S
        q1    = y[ind_q1]
        q2    = y[ind_q2]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Residue :
        # Lagrange multiplier of this interaction
        lamb_ = lamb[ind_c]
        # Elongation term
        AB =  position(q2, GP_Rs2) -  position(q1, GP_Rs1)
        # Jacobian of residue terms
        Ca = - psi_v_3D(q1, GP_Rs1)
        Cb =   psi_v_3D(q2, GP_Rs2)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1] += jac_psi_f_3D(lamb_, zer3.copy(), GP_Rs1)
        matrices.jac_q[self.ind_q2_q2] -= jac_psi_f_3D(lamb_, zer3.copy(), GP_Rs2)
        matrices.C[self.ind_c_q1]       = Ca
        matrices.C[self.ind_c_q2]       = Cb
        matrices.B[ind_q1]             -= Ca.T @ lamb_
        matrices.B[ind_q2]             -= Cb.T @ lamb_
        matrices.D[ind_c]               = AB
        return matrices

    def newmark(self, t, y, lamb, matrices):
        """
        Terms from Spherical_2s (kinematic) for newmark solver.

        If A is atached to the first body and B the second one.
        The kinepatic constrains is given by :
            AB = 0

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
        i = Spherical_2s()
        i._copy(self)
        i.ind_c      = self.ind_c
        i.bmgt_2xiw0 = self.bmgt_2xiw0
        i.bmgt_w02   = self.bmgt_w02

        i.GP_Rs1     = self.GP_Rs1

        i.ind_q2     = self.ind_q2
        i.ind_dq2    = self.ind_dq2
        i.GP_Rs2     = self.GP_Rs2

        i.ind_q1_q1 = self.ind_q1_q1
        i.ind_q2_q2 = self.ind_q2_q2
        i.ind_c_q1  = self.ind_c_q1
        i.ind_c_q2  = self.ind_c_q2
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

        s += ".ind_q2 \t = {}\n".format(self.ind_q2)
        s += ".ind_dq2  = {}\n".format(self.ind_dq2)
        s += ".GP_Rs2  = {}\n".format(self.GP_Rs2)

        s += ".ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        s += ".ind_q2_q2  = {}\n".format(self.ind_q2_q2)
        s += ".ind_c_q1  = {}\n".format(self.ind_c_q1)
        s += ".ind_c_q2  = {}\n".format(self.ind_c_q2)
        return s


