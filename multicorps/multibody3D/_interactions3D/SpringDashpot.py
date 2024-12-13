# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F.RENAUD and A.DEBARBOUILLE
"""

import numpy as np
from .._utils3D import I_3, I_4, zer3, zer33, zer34, zer37, MatConj, zer4, I_43_inf
from .._interaction3D import Interaction

Nul_k = {'dep': np.array([-1, 1]), 'F': np.zeros((2))}
Nul_c = {'dep': np.array([-1, 1]), 'F': np.zeros((2))}


class SpringDashpot_F_2s(Interaction):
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
    label : string
        Name given to the interaction instance.
    n_c     : int
        Number of constrans equations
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
        Local coordinate of frame of the first solid
    ind_q2  : np.array 8 x 1
        Indexes position of second solid imply in diferential system equation
        of multibody.
    ind_dq2 : np.array 8 x 1
        Indexes velocity of second solid imply in diferential system equation
        of multibody.
    GP_Rs2  : np.array 3 x 1
        Local coordinate of frame of the second solid.
    k_dep   : list of float
        Displacement values for the stiffness law in x direction.
    k_F    : list of float
        Forces values for the stiffness law in z direction.
    c_dep  : list of float
        Displacement values for the damping law in x direction.
    c_F    : list of float
        Forces values for the damping law in z direction.

    """

    def __init__(self, tag_S=["tag_S1", "tag_S2"], tag_F=["tag_F1", "tag_F2"],
                 k=0, c=0, L0=0, F0=0):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Behaviour laws
        self.k   = k
        self.c   = c
        # Parameters set by the ._build() method
        self.GP_Rs1  = []

        self.ind_q2  = []
        self.ind_dq2 = []
        self.GP_Rs2  = []

        self.ind_q1_q1 = []
        self.ind_q1_q2 = []
        self.ind_q2_q1 = []
        self.ind_q2_q2 = []

        self.k_dF  = []
        self.c_dF  = []
        self.F0    = F0
        self.L0    = L0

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
        self.ind_q1    = s1.ind_q
        self.ind_dq1   = s1.ind_dq
        self.ind_q2    = s2.ind_q
        self.ind_dq2   = s2.ind_dq
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])
        self.ind_q1_q2 = np.ix_(self.ind_q1[:7], self.ind_q2[:7])
        self.ind_q2_q1 = np.ix_(self.ind_q2[:7], self.ind_q1[:7])
        self.ind_q2_q2 = np.ix_(self.ind_q2[:7], self.ind_q2[:7])

    def fun(self, t, y, matrices):
        """
        Terms from SpringDashpot_F_2s (dynamic) for ivp solver.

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
        q1  = y[ind_q1]
        dq1 = y[ind_dq1]
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Position and Velocity term d_AB
        AB_0    = self.position(q2, GP_Rs2) - self.position(q1, GP_Rs1)
        Norm_AB = np.linalg.norm(AB_0)
        d_AB_0  = self.velocity(q2, dq2, GP_Rs2) - self.velocity(q1, dq1, GP_Rs1)
        u       = AB_0 / Norm_AB
        # Bushing force
        Force     = self.k * (Norm_AB - self.L0) + self.c * d_AB_0 @ u
        F_bushing = (self.F0 + Force) * u
        # Virtual power
        P1 = self.virtual_power( F_bushing, zer3, q1, GP_Rs1)
        P2 = self.virtual_power(-F_bushing, zer3, q2, GP_Rs2)
        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.B[ind_q2] += P2
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from SpringDashpot_F_2s (dynamic) for the ivp solver.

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
        q1    = y[ind_q1]

        dq1   = y[ind_dq1]
        # Solid 2
        q2    = y[ind_q2]
        dq2   = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Position and Velocity term d_AB
        AB_0        = self.position(q2, GP_Rs2) - self.position(q1, GP_Rs1)
        Norm_AB     = np.linalg.norm(AB_0)
        d_AB_0      = self.velocity(q2, dq2, GP_Rs2) - self.velocity(q1, dq1, GP_Rs1)
        u           = AB_0 / Norm_AB
        Proj_dAB_u  = d_AB_0 @ u

        d_AB_q1  = - self.psi_v_3D(q1,  GP_Rs1)
        d_AB_q2  =   self.psi_v_3D(q2,  GP_Rs2)
        d_dAB_q1 = - self.jac_psi_a_3D(dq1, GP_Rs1)
        d_dAB_q2 =   self.jac_psi_a_3D(dq2, GP_Rs2)
        # Bushing force
        Force     = self.k * (Norm_AB - self.L0) + self.c * d_AB_0 @ u
        F_bushing = (self.F0 + Force) * u

        d_F_raid_x  = self.k * ((1 - self.L0) * I_3 + self.L0 * u @ u.T)
        d_F_amor_x  = self.c * (u @ d_AB_0.T - Proj_dAB_u * I_3) @ (I_3 - u @ u.T) / Norm_AB
        d_F_amor_dx = self.c * u @ u.T
        d_F_q1      = (d_F_raid_x + d_F_amor_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q1 + d_F_amor_x @ d_dAB_q1
        d_F_q2      = (d_F_raid_x + d_F_amor_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q2 + d_F_amor_x @ d_dAB_q2
        d_F_dq1     = d_F_amor_dx @ d_AB_q1
        d_F_dq2     = d_F_amor_dx @ d_AB_q2
        # Jacobian virtual power
        P1_q1  = self.virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + self.jac_psi_f_3D( F_bushing, zer3, GP_Rs1)
        P1_q2  = self.virtual_power( d_F_q2, zer37, q1, GP_Rs1)
        P2_q1  = self.virtual_power(-d_F_q1, zer37, q2, GP_Rs2)
        P2_q2  = self.virtual_power(-d_F_q2, zer37, q2, GP_Rs2) \
            + self.jac_psi_f_3D(-F_bushing, zer3, GP_Rs2)

        P1_dq1 = self.virtual_power( d_F_dq1, zer37, q1, GP_Rs1)
        P1_dq2 = self.virtual_power( d_F_dq2, zer37, q1, GP_Rs1)
        P2_dq1 = self.virtual_power(-d_F_dq1, zer37, q2, GP_Rs2)
        P2_dq2 = self.virtual_power(-d_F_dq2, zer37, q2, GP_Rs2)
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1]   += P1_q1
        matrices.jac_q[self.ind_q1_q2]   += P1_q2
        matrices.jac_q[self.ind_q2_q1]   += P2_q1
        matrices.jac_q[self.ind_q2_q2]   += P2_q2

        matrices.jac_dq[self.ind_q1_q1] += P1_dq1
        matrices.jac_dq[self.ind_q1_q2] += P1_dq2
        matrices.jac_dq[self.ind_q2_q1] += P2_dq1
        matrices.jac_dq[self.ind_q2_q2] += P2_dq2
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from SpringDashpot_F_2s (dynamic) for static solver.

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
        # Solid 1
        q1    = y[ind_q1]
        # Solid 2
        q2    = y[ind_q2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Position and Velocity term d_AB
        AB_0    = self.position(q2, GP_Rs2) - self.position(q1, GP_Rs1)
        Norm_AB     = np.linalg.norm(AB_0)
        u           = AB_0 / Norm_AB

        d_AB_q1 = - self.psi_v_3D(q1,  GP_Rs1)
        d_AB_q2 = - self.psi_v_3D(q2,  GP_Rs2)
        # Bushing force
        Force     = self.k * (Norm_AB - self.L0)
        F_bushing = (self.F0 + Force) * u

        d_F_raid_x  = self.k * ((1 - self.L0) * I_3 + self.L0 * u @ u.T)
        d_F_q1      = (d_F_raid_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q1
        d_F_q2      = (d_F_raid_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q2
        # Jacobian virtual power
        P1     = self.virtual_power( F_bushing, zer3, q1, GP_Rs1)
        P2     = self.virtual_power(-F_bushing, zer3, q2, GP_Rs2)
        P1_q1  = self.virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + self.jac_psi_f_3D( F_bushing, zer3, GP_Rs1)
        P1_q2  = self.virtual_power( d_F_q2, zer37, q1, GP_Rs1)
        P2_q1  = self.virtual_power(-d_F_q1, zer37, q2, GP_Rs2)
        P2_q2  = self.virtual_power(-d_F_q2, zer37, q2, GP_Rs2) \
            + self.jac_psi_f_3D(-F_bushing, zer3, GP_Rs2)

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
        Terms from SpringDashpot_F_2s (dynamic) for newmark solver.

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
        q1  = y[ind_q1]
        dq1 = y[ind_dq1]
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Position and Velocity term d_AB
        AB_0        = self.position(q2, GP_Rs2) - self.position(q1, GP_Rs1)
        Norm_AB     = np.linalg.norm(AB_0)
        d_AB_0      = self.velocity(q2, dq2, GP_Rs2) - self.velocity(q1, dq1, GP_Rs1)
        u           = AB_0 / Norm_AB
        Proj_dAB_u  = d_AB_0 @ u
        # Jacobian of elongation and derivation
        d_AB_q1  = - self.psi_v_3D(q1,  GP_Rs1)
        d_AB_q2  =   self.psi_v_3D(q2,  GP_Rs2)
        d_dAB_q1 = - self.jac_psi_a_3D(dq1, GP_Rs1)
        d_dAB_q2 =   self.jac_psi_a_3D(dq2, GP_Rs2)
        # Bushing force
        Force     = self.k * (Norm_AB - self.L0) + self.c * d_AB_0 @ u
        F_bushing = (self.F0 + Force) * u
        # Jacobian of forces

        d_F_raid_x  = self.k * ((1 - self.L0) * I_3 + self.L0 * u @ u.T)
        d_F_amor_x  = self.c * (u @ d_AB_0.T - Proj_dAB_u * I_3) @ (I_3 - u @ u.T) / Norm_AB
        d_F_amor_dx = self.c * u @ u.T
        d_F_q1      = (d_F_raid_x + d_F_amor_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q1 + d_F_amor_x @ d_dAB_q1
        d_F_q2      = (d_F_raid_x + d_F_amor_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q2 + d_F_amor_x @ d_dAB_q2
        d_F_dq1     = d_F_amor_dx @ d_AB_q1
        d_F_dq2     = d_F_amor_dx @ d_AB_q2
        # Virtual power
        P1 = self.virtual_power( F_bushing, zer3, q1, GP_Rs1)
        P2 = self.virtual_power(-F_bushing, zer3, q2, GP_Rs2)
        # Jacobian virtual power
        P1_q1  = self.virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + self.jac_psi_f_3D( F_bushing, zer3, GP_Rs1)
        P1_q2  = self.virtual_power( d_F_q2, zer37, q1, GP_Rs1)
        P2_q1  = self.virtual_power(-d_F_q1, zer37, q2, GP_Rs2)
        P2_q2  = self.virtual_power(-d_F_q2, zer37, q2, GP_Rs2) \
            + self.jac_psi_f_3D(-F_bushing, zer3, GP_Rs2)

        P1_dq1 = self.virtual_power( d_F_dq1, zer37, q1, GP_Rs1)
        P1_dq2 = self.virtual_power( d_F_dq2, zer37, q1, GP_Rs1)
        P2_dq1 = self.virtual_power(-d_F_dq1, zer37, q2, GP_Rs2)
        P2_dq2 = self.virtual_power(-d_F_dq2, zer37, q2, GP_Rs2)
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
        i = SpringDashpot_F_2s()
        i._copy(self)
        i.ind_c   = self.ind_c

        i.GP_Rs1  = self.GP_Rs1

        i.ind_q2  = self.ind_q2
        i.ind_dq2 = self.ind_dq2
        i.GP_Rs2  = self.GP_Rs2

        i.k     = self.k
        i.c     = self.c
        i.L0     = self.L0
        i.F0     = self.F0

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

        s += ".k = {}\n".format(self.k)
        s += ".c = {}\n".format(self.c)
        s += ".L0 = {}\n".format(self.L0)
        s += ".F0 = {}\n".format(self.F0)

        s += ".c.ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        s += ".c.ind_q1_q2  = {}\n".format(self.ind_q1_q2)
        s += ".c.ind_q2_q1  = {}\n".format(self.ind_q2_q1)
        s += ".c.ind_q2_q2  = {}\n".format(self.ind_q2_q2)
        return s


class SpringDashpot_F_1sFix(Interaction):
    """
    This interaction propagate forces between two solids.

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
    ind_q1  : np.array 8 x 1
        Indexes position of first solid imply in diferential system equation of
        multibody.
    ind_dq1 : np.array 8 x 1
        Indexes velocity of first solid imply in diferential system equation of
        multibody.
    GP_Rs1  : np.array 3 x 1
        Local coordinate of frame of the first solid.
    ind_q2  : np.array 8 x 1
        Indexes position of second solid imply in diferential system equation
        of multibody.
    ind_dq2 : np.array 8 x 1
        Indexes velocity of second solid imply in diferential system equation
        of multibody.
    GP_Rs2  : np.array 3 x 1
        Local coordinate of frame of the second solid.
    k_dep   : list of float
        Displacement values for the stiffness law in x direction.
    k_F     : list of float
        Tork values for the stiffness law in z direction.
    c_dep   : list of float
        Displacement values for the damping law in x direction.
    c_F     : list of float
        Tork values for the damping law in z direction.

    """

    def __init__(self, tag_S="tag_S1", tag_F="tag_F1", OP_R0=np.zeros(3),
                 k=0, c=0, L0=0, F0=0):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Position of ball center in the galilean frame
        self.OP_R0 = OP_R0
        # Behaviour laws
        self.k   = k

        self.c   = c
        # Parameters set by the ._build() method
        self.GP_Rs1 = []

        self.ind_q1_q1 = []

        self.k_dF  = []
        self.c_dF  = []
        self.F0    = F0
        self.L0    = L0

    def _build(self, solids, param, info):
        # Solid 1
        s1 = solids[self.tag_S[0]]
        f1 = s1.frames[self.tag_F[0]]
        self.GP_Rs1  = f1.position
        # Indexes initialization
        self.ind_q1  = s1.ind_q
        self.ind_dq1 = s1.ind_dq
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])

    def fun(self, t, y, matrices):
        """
        Terms from SpringDashpot_F_1sFix (dynamic) for ivp solver.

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
        # Solid 1
        q1  = y[ind_q1]
        dq1 = y[ind_dq1]

        GP_Rs1 = self.GP_Rs1

        # Position and Velocity term d_AB
        AB_0    = self.OP_R0 - self.position(q1, GP_Rs1)
        Norm_AB = np.linalg.norm(AB_0)
        d_AB_0  = - self.velocity(q1, dq1, GP_Rs1)
        u       = AB_0 / Norm_AB
        # Bushing force
        Force     = self.k * (Norm_AB - self.L0) + self.c * d_AB_0 @ u
        F_bushing = (self.F0 + Force) * u
        # Virtual power
        P1 = self.virtual_power( F_bushing, zer3, q1, GP_Rs1)
        # Matrix assembly
        matrices.B[ind_q1] += P1
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from SpringDashpot_F_1sFix (dynamic) for the ivp solver.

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
        q1    = y[ind_q1]
        dq1 = y[ind_dq1]
        # Solid 2
        GP_Rs1 = self.GP_Rs1

        # Position and Velocity term d_AB
        AB_0        = self.OP_R0 - self.position(q1, GP_Rs1)
        Norm_AB     = np.linalg.norm(AB_0)
        d_AB_0      = - self.velocity(q1, dq1, GP_Rs1)
        u           = AB_0 / Norm_AB
        Proj_dAB_u = d_AB_0 @ u

        d_AB_q1  = - self.psi_v_3D(q1,  GP_Rs1)
        d_dAB_q1 = - self.jac_psi_a_3D(dq1, GP_Rs1)
        # Bushing force
        Force     = self.k * (Norm_AB - self.L0) + self.c * d_AB_0 @ u
        F_bushing = (self.F0 + Force) * u


        d_F_raid_x  = self.k * ((1 - self.L0) * I_3 + self.L0 * u @ u.T)
        d_F_amor_x  = self.c * (u @ d_AB_0.T - Proj_dAB_u * I_3) @ (I_3 - u @ u.T) / Norm_AB
        d_F_amor_dx = self.c * u @ u.T
        d_F_q1      = (d_F_raid_x + d_F_amor_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q1 + d_F_amor_x @ d_dAB_q1
        d_F_dq1     = d_F_amor_dx @ d_AB_q1
        # Jacobian virtual power
        P1_q1  = self.virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + self.jac_psi_f_3D( F_bushing, zer3, GP_Rs1)

        P1_dq1 = self.virtual_power( d_F_dq1, zer37, q1, GP_Rs1)
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        matrices.jac_dq[self.ind_q1_q1] += P1_dq1
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from SpringDashpot_F_1sFix (dynamic) for static solver.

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
        # Solid 1
        q1    = y[ind_q1]
        # Solid 2
        GP_Rs1 = self.GP_Rs1
        # Position and Velocity term d_AB
        AB_0       = self.OP_R0 - self.position(q1, GP_Rs1)
        Norm_AB    = np.linalg.norm(AB_0)
        u          = AB_0 / Norm_AB

        d_AB_q1    = - self.psi_v_3D(q1,  GP_Rs1)
        # Bushing force
        Force     = self.k * (Norm_AB - self.L0)
        F_bushing = (self.F0 + Force) * u

        d_F_raid_x  = self.k * ((1 - self.L0) * I_3 + self.L0 * u @ u.T)
        d_F_q1     = self.k @ d_AB_q1
        # Jacobian virtual power
        P1     = self.virtual_power( F_bushing, zer3, q1, GP_Rs1)
        P1_q1  = self.virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + self.jac_psi_f_3D( F_bushing, zer3, GP_Rs1)
        # Matrix assembly
        matrices.B[ind_q1]              += P1
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        return matrices

    def newmark(self, t, y, lamb, matrices):                                    # Pas défini
        """
        Terms from SpringDashpot_F_1sFix (dynamic) for newmark solver.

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
        # Solid 1
        q1  = y[ind_q1]
        dq1 = y[ind_dq1]

        GP_Rs1 = self.GP_Rs1

        # Position and Velocity term d_AB
        AB_0       = self.OP_R0 - self.position(q1, GP_Rs1)
        Norm_AB    = np.linalg.norm(AB_0)
        d_AB_0     = - self.velocity(q1, dq1, GP_Rs1)
        u          = AB_0 / Norm_AB
        Proj_dAB_u = d_AB_0 @ u
        # Jacobian of elongation
        d_AB_q1  = - self.psi_v_3D(q1,  GP_Rs1)
        d_dAB_q1 = - self.jac_psi_a_3D(dq1, GP_Rs1)
        # Bushing force
        Force     = self.k * (Norm_AB - self.L0) + self.c * d_AB_0 @ u
        F_bushing = (self.F0 + Force) * u
        # Jacobian of forces

        d_F_raid_x  = self.k * ((1 - self.L0) * I_3 + self.L0 * u @ u.T)
        d_F_amor_x  = self.c * (u @ d_AB_0.T - Proj_dAB_u * I_3) @ (I_3 - u @ u.T) / Norm_AB
        d_F_amor_dx = self.c * u @ u.T
        d_F_q1      = (d_F_raid_x + d_F_amor_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q1 + d_F_amor_x @ d_dAB_q1
        d_F_dq1     = d_F_amor_dx @ d_AB_q1
        # Virtual power
        P1 = self.virtual_power( F_bushing, zer3, q1, GP_Rs1)
        # Jacobian virtual power
        P1_q1  = self.virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + self.jac_psi_f_3D( F_bushing, zer3, GP_Rs1)

        P1_dq1 = self.virtual_power( d_F_dq1, zer37, q1, GP_Rs1)
        # Matrix assembly
        matrices.B[ind_q1]              += P1
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        matrices.jac_dq[self.ind_q1_q1] += P1_dq1
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = SpringDashpot_F_1sFix()
        i._copy(self)
        i.ind_c   = self.ind_c

        i.GP_Rs1  = self.GP_Rs1

        i.ind_q2  = self.ind_q2
        i.ind_dq2 = self.ind_dq2
        i.GP_Rs2  = self.GP_Rs2

        i.k       = self.k
        i.c       = self.c
        i.L0     = self.L0
        i.F0     = self.F0

        i.ind_q1_q1 = self.ind_q1_q1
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

        s += ".k = {}\n".format(self.k)
        s += ".c = {}\n".format(self.c)
        s += ".L0 = {}\n".format(self.L0)
        s += ".F0 = {}\n".format(self.F0)

        s += ".c.ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        return s


class SpringDashpotNL_F_2s(Interaction):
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
    label : string
        Name given to the interaction instance.
    n_c     : int
        Number of constrans equations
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
        Local coordinate of frame of the first solid
    ind_q2  : np.array 8 x 1
        Indexes position of second solid imply in diferential system equation
        of multibody.
    ind_dq2 : np.array 8 x 1
        Indexes velocity of second solid imply in diferential system equation
        of multibody.
    GP_Rs2  : np.array 3 x 1
        Local coordinate of frame of the second solid.
    k_dep   : list of float
        Displacement values for the stiffness law in x direction.
    k_F    : list of float
        Forces values for the stiffness law in z direction.
    c_dep  : list of float
        Displacement values for the damping law in x direction.
    c_F    : list of float
        Forces values for the damping law in z direction.

    """

    def __init__(self, tag_S=["tag_S1", "tag_S2"], tag_F=["tag_F1", "tag_F2"],
                 k=Nul_k, c=Nul_c, L0=0, F0=0):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Behaviour laws
        self.k_dep = k['dep']
        self.k_F   = k['F']

        self.c_dep = c['dep']
        self.c_F   = c['F']
        # Parameters set by the ._build() method
        self.GP_Rs1  = []

        self.ind_q2  = []
        self.ind_dq2 = []
        self.GP_Rs2  = []

        self.ind_q1_q1 = []
        self.ind_q1_q2 = []
        self.ind_q2_q1 = []
        self.ind_q2_q2 = []

        self.k_dF  = []
        self.c_dF  = []
        self.F0    = F0
        self.L0    = L0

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
        # Behaviour law
        self.k_dF  = np.diff(self.k_F) / np.diff(self.k_dep)
        self.c_dF  = np.diff(self.c_F) / np.diff(self.c_dep)

    def fun(self, t, y, matrices):
        """
        Terms from SpringDashpot_F_2s (dynamic) for ivp solver.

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
        q1  = y[ind_q1]
        dq1 = y[ind_dq1]
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Position and Velocity term d_AB
        AB_0    = self.position(q2, GP_Rs2) - self.position(q1, GP_Rs1)
        Norm_AB = np.linalg.norm(AB_0)
        d_AB_0  = self.velocity(q2, dq2, GP_Rs2) - self.velocity(q1, dq1, GP_Rs1)
        u       = AB_0 / Norm_AB
        # Bushing force
        Force     = self.interpol_aug(self.k_dep, self.k_F, Norm_AB - self.L0) + self.interpol_aug(self.c_dep, self.c_F, d_AB_0 @ u)
        F_bushing = (self.F0 + Force) * u
        # Virtual power
        P1 = self.virtual_power( F_bushing, zer3, q1, GP_Rs1)
        P2 = self.virtual_power(-F_bushing, zer3, q2, GP_Rs2)
        # Matrix assembly
        matrices.B[ind_q1] += P1
        matrices.B[ind_q2] += P2
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from SpringDashpot_F_2s (dynamic) for the ivp solver.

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
        q1    = y[ind_q1]
        q1_et = self.projection_inv(I_3) @ q1

        dq1   = y[ind_dq1]
        # Solid 2
        q2    = y[ind_q2]
        dq2   = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Position and Velocity term d_AB
        AB_0        = self.position(q2, GP_Rs2) - self.position(q1, GP_Rs1)
        Norm_AB     = np.linalg.norm(AB_0)
        d_AB_0      = self.velocity(q2, dq2, GP_Rs2) - self.velocity(q1, dq1, GP_Rs1)
        u           = AB_0 / Norm_AB
        Proj_dAB_u  = d_AB_0 @ u

        d_AB_q1  = - self.psi_v_3D(q1,  GP_Rs1)
        d_AB_q2  =   self.psi_v_3D(q2,  GP_Rs2)
        d_dAB_q1 = - self.jac_psi_a_3D(dq1, GP_Rs1)
        d_dAB_q2 =   self.jac_psi_a_3D(dq2, GP_Rs2)
        # Bushing force
        Force_raid = self.interpol_aug(self.k_dep, self.k_F, Norm_AB - self.L0)
        Force_amor = self.interpol_aug(self.c_dep, self.c_F, d_AB_0 @ u)
        F_bushing  = (self.F0 + Force_raid + Force_amor) * u

        draid = self.dico_search_aug(self.kx_dep, self.kx_dF, Norm_AB- self.L0)
        damor = self.dico_search_aug(self.cx_dep, self.cx_dF, Proj_dAB_u)

        d_F_raid_x  = self.k * ((1 - self.L0) * I_3 + self.L0 * u @ u.T)
        d_F_amor_x  = self.c * (u @ d_AB_0.T - Proj_dAB_u * I_3) @ (I_3 - u @ u.T) / Norm_AB
        d_F_amor_dx = self.c * u @ u.T
        d_F_q1      = (d_F_raid_x + d_F_amor_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q1 + d_F_amor_x @ d_dAB_q1
        d_F_q2      = (d_F_raid_x + d_F_amor_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q2 + d_F_amor_x @ d_dAB_q2
        d_F_dq1     = d_F_amor_dx @ d_AB_q1
        d_F_dq2     = d_F_amor_dx @ d_AB_q2
        # Jacobian virtual power
        P1_q1  = self.virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + self.jac_psi_f_3D( F_bushing, zer3, GP_Rs1)
        P1_q2  = self.virtual_power( d_F_q2, zer37, q1, GP_Rs1)
        P2_q1  = self.virtual_power(-d_F_q1, zer37, q2, GP_Rs2)
        P2_q2  = self.virtual_power(-d_F_q2, zer37, q2, GP_Rs2) \
            + self.jac_psi_f_3D(-F_bushing, zer3, GP_Rs2)

        P1_dq1 = self.virtual_power( d_F_dq1, zer37, q1, GP_Rs1)
        P1_dq2 = self.virtual_power( d_F_dq2, zer37, q1, GP_Rs1)
        P2_dq1 = self.virtual_power(-d_F_dq1, zer37, q2, GP_Rs2)
        P2_dq2 = self.virtual_power(-d_F_dq2, zer37, q2, GP_Rs2)
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1]   += P1_q1
        matrices.jac_q[self.ind_q1_q2]   += P1_q2
        matrices.jac_q[self.ind_q2_q1]   += P2_q1
        matrices.jac_q[self.ind_q2_q2]   += P2_q2

        matrices.jac_dq[self.ind_q1_q1] += P1_dq1
        matrices.jac_dq[self.ind_q1_q2] += P1_dq2
        matrices.jac_dq[self.ind_q2_q1] += P2_dq1
        matrices.jac_dq[self.ind_q2_q2] += P2_dq2
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from SpringDashpot_F_2s (dynamic) for static solver.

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
        # Solid 1
        q1    = y[ind_q1]
        q1_et = self.projection_inv(I_3) @ q1
        # Solid 2
        q2    = y[ind_q2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Position and Velocity term d_AB
        AB_0    = self.position(q2, GP_Rs2) - self.position(q1, GP_Rs1)
        Norm_AB = np.linalg.norm(AB_0)
        u       = AB_0 / Norm_AB

        d_AB_q1 = - self.psi_v_3D(q1,  GP_Rs1)
        d_AB_q2 = - self.psi_v_3D(q2,  GP_Rs2)
        # Bushing force
        Force_raid = self.interpol_aug(self.k_dep, self.k_F, Norm_AB - self.L0)
        F_bushing  = (self.F0 + Force_raid) * u

        draid      = self.dico_search_aug(self.kx_dep, self.kx_dF, Norm_AB- self.L0)

        d_F_raid_x  = self.k * ((1 - self.L0) * I_3 + self.L0 * u @ u.T)
        d_F_q1      = (d_F_raid_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q1
        d_F_q2      = (d_F_raid_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q2
        # Jacobian virtual power
        P1     = self.virtual_power( F_bushing, zer3, q1, GP_Rs1)
        P2     = self.virtual_power(-F_bushing, zer3, q2, GP_Rs2)
        P1_q1  = self.virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + self.jac_psi_f_3D( F_bushing, zer3, GP_Rs1)
        P1_q2  = self.virtual_power( d_F_q2, zer37, q1, GP_Rs1)
        P2_q1  = self.virtual_power(-d_F_q1, zer37, q2, GP_Rs2)
        P2_q2  = self.virtual_power(-d_F_q2, zer37, q2, GP_Rs2) \
            + self.jac_psi_f_3D(-F_bushing, zer3, GP_Rs2)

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
        Terms from SpringDashpot_F_2s (dynamic) for newmark solver.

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
        q1  = y[ind_q1]
        q1_et = self.projection_inv(I_3) @ q1
        dq1 = y[ind_dq1]
        # Solid 2
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Position and Velocity term d_AB
        AB_0    = self.position(q2, GP_Rs2) - self.position(q1, GP_Rs1)
        Norm_AB = np.linalg.norm(AB_0)
        d_AB_0  = self.velocity(q2, dq2, GP_Rs2) - self.velocity(q1, dq1, GP_Rs1)
        u           = AB_0 / Norm_AB
        Proj_dAB_u  = d_AB_0 @ u
        # Jacobian of elongation and derivation
        d_AB_q1  = - self.psi_v_3D(q1,  GP_Rs1)
        d_AB_q2  =   self.psi_v_3D(q2,  GP_Rs2)
        d_dAB_q1 = - self.jac_psi_a_3D(dq1, GP_Rs1)
        d_dAB_q2 =   self.jac_psi_a_3D(dq2, GP_Rs2)
        # Bushing force
        Force_raid = self.interpol_aug(self.k_dep, self.k_F, Norm_AB - self.L0)
        Force_amor = self.interpol_aug(self.c_dep, self.c_F, d_AB_0 @ u)
        F_bushing  = (self.F0 + Force_raid + Force_amor) * u
        # Jacobian of forces
        draid = self.dico_search_aug(self.kx_dep, self.kx_dF, Norm_AB- self.L0)
        damor = self.dico_search_aug(self.cx_dep, self.cx_dF, Proj_dAB_u)

        d_F_raid_x  = self.k * ((1 - self.L0) * I_3 + self.L0 * u @ u.T)
        d_F_amor_x  = self.c * (u @ d_AB_0.T - Proj_dAB_u * I_3) @ (I_3 - u @ u.T) / Norm_AB
        d_F_amor_dx = self.c * u @ u.T
        d_F_q1      = (d_F_raid_x + d_F_amor_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q1 + d_F_amor_x @ d_dAB_q1
        d_F_q2      = (d_F_raid_x + d_F_amor_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q2 + d_F_amor_x @ d_dAB_q2
        d_F_dq1     = d_F_amor_dx @ d_AB_q1
        d_F_dq2     = d_F_amor_dx @ d_AB_q2
        # Virtual power
        P1 = self.virtual_power( F_bushing, zer3, q1, GP_Rs1)
        P2 = self.virtual_power(-F_bushing, zer3, q2, GP_Rs2)
        # Jacobian virtual power
        P1_q1  = self.virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + self.jac_psi_f_3D( F_bushing, zer3, GP_Rs1)
        P1_q2  = self.virtual_power( d_F_q2, zer37, q1, GP_Rs1)
        P2_q1  = self.virtual_power(-d_F_q1, zer37, q2, GP_Rs2)
        P2_q2  = self.virtual_power(-d_F_q2, zer37, q2, GP_Rs2) \
            + self.jac_psi_f_3D(-F_bushing, zer3, GP_Rs2)

        P1_dq1 = self.virtual_power( d_F_dq1, zer37, q1, GP_Rs1)
        P1_dq2 = self.virtual_power( d_F_dq2, zer37, q1, GP_Rs1)
        P2_dq1 = self.virtual_power(-d_F_dq1, zer37, q2, GP_Rs2)
        P2_dq2 = self.virtual_power(-d_F_dq2, zer37, q2, GP_Rs2)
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
        i = SpringDashpotNL_F_2s()
        i._copy(self)
        i.ind_c   = self.ind_c

        i.GP_Rs1  = self.GP_Rs1

        i.ind_q2  = self.ind_q2
        i.ind_dq2 = self.ind_dq2
        i.GP_Rs2  = self.GP_Rs2

        i.k_dep   = self.k_dep.copy()
        i.k_F     = self.k_F.copy()
        i.k_dF    = self.k_dF.copy()

        i.c_dep   = self.c_dep.copy()
        i.c_F     = self.c_F.copy()
        i.c_dF    = self.c_dF.copy()

        i.L0     = self.L0
        i.F0     = self.F0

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

        s += ".k.x_dep  = {}\n".format(self.k_dep)
        s += ".k.x_F  = {}\n".format(self.k_F)
        s += ".k.x_dF  = {}\n".format(self.k_dF)

        s += ".c.x_dep  = {}\n".format(self.c_dep)
        s += ".c.x_F  = {}\n".format(self.c_F)
        s += ".c.x_dF  = {}\n".format(self.c_dF)

        s += ".L0 = {}\n".format(self.L0)
        s += ".F0 = {}\n".format(self.F0)

        s += ".c.ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        s += ".c.ind_q1_q2  = {}\n".format(self.ind_q1_q2)
        s += ".c.ind_q2_q1  = {}\n".format(self.ind_q2_q1)
        s += ".c.ind_q2_q2  = {}\n".format(self.ind_q2_q2)
        return s


class SpringDashpotNL_F_1sFix(Interaction):
    """
    This interaction propagate forces between two solids.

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
    ind_q1  : np.array 8 x 1
        Indexes position of first solid imply in diferential system equation of
        multibody.
    ind_dq1 : np.array 8 x 1
        Indexes velocity of first solid imply in diferential system equation of
        multibody.
    GP_Rs1  : np.array 3 x 1
        Local coordinate of frame of the first solid.
    ind_q2  : np.array 8 x 1
        Indexes position of second solid imply in diferential system equation
        of multibody.
    ind_dq2 : np.array 8 x 1
        Indexes velocity of second solid imply in diferential system equation
        of multibody.
    GP_Rs2  : np.array 3 x 1
        Local coordinate of frame of the second solid.
    k_dep   : list of float
        Displacement values for the stiffness law in x direction.
    k_F     : list of float
        Tork values for the stiffness law in z direction.
    c_dep   : list of float
        Displacement values for the damping law in x direction.
    c_F     : list of float
        Tork values for the damping law in z direction.

    """

    def __init__(self, tag_S="tag_S1", tag_F="tag_F1", OP_R0=np.zeros(3),
                 k=Nul_k, c=Nul_c, L0=0, F0=0):
        super().__init__()
        # Number of contraints equations
        self.n_c   = 0
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Position of ball center in the galilean frame
        self.OP_R0 = OP_R0
        # Behaviour laws
        self.k_dep = k['dep']
        self.k_F   = k['F']

        self.c_dep = c['dep']
        self.c_F   = c['F']
        # Parameters set by the ._build() method
        self.GP_Rs1 = []

        self.ind_q1_q1 = []

        self.k_dF  = []
        self.c_dF  = []
        self.F0    = F0
        self.L0    = L0

    def _build(self, solids, param, info):
        # Solid 1
        s1 = solids[self.tag_S[0]]
        f1 = s1.frames[self.tag_F[0]]
        self.GP_Rs1  = f1.position
        # Indexes initialization
        self.ind_q1  = s1.ind_q
        self.ind_dq1 = s1.ind_dq
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])
        # Behaviour law
        self.k_dF  = np.diff(self.k_F) / np.diff(self.k_dep)
        self.c_dF  = np.diff(self.c_F) / np.diff(self.c_dep)

    def fun(self, t, y, matrices):
        """
        Terms from SpringDashpot_F_1sFix (dynamic) for ivp solver.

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
        # Solid 1
        q1  = y[ind_q1]
        dq1 = y[ind_dq1]

        GP_Rs1 = self.GP_Rs1

        # Position and Velocity term d_AB
        AB_0    = self.OP_R0 - self.position(q1, GP_Rs1)
        Norm_AB = np.linalg.norm(AB_0)
        d_AB_0  = - self.velocity(q1, dq1, GP_Rs1)
        u       = AB_0 / Norm_AB
        # Bushing force
        Force     = self.interpol_aug(self.k_dep, self.k_F, Norm_AB - self.L0) + self.interpol_aug(self.c_dep, self.c_F, d_AB_0 @ u)
        F_bushing = (self.F0 + Force) * u
        # Virtual power
        P1 = self.virtual_power( F_bushing, zer3, q1, GP_Rs1)
        # Matrix assembly
        matrices.B[ind_q1] += P1
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from SpringDashpot_F_1sFix (dynamic) for the ivp solver.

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
        q1    = y[ind_q1]
        dq1 = y[ind_dq1]
        # Solid 2
        GP_Rs1 = self.GP_Rs1

        # Position and Velocity term d_AB
        AB_0        = self.OP_R0 - self.position(q1, GP_Rs1)
        Norm_AB     = np.linalg.norm(AB_0)
        d_AB_0      = - self.velocity(q1, dq1, GP_Rs1)
        u           = AB_0 / Norm_AB
        Proj_dAB_u = d_AB_0 @ u

        d_AB_q1  = - self.psi_v_3D(q1,  GP_Rs1)
        d_dAB_q1 = - self.jac_psi_a_3D(dq1, GP_Rs1)
        # Bushing force
        Force_raid = self.interpol_aug(self.k_dep, self.k_F, Norm_AB - self.L0)
        Force_amor = self.interpol_aug(self.c_dep, self.c_F, d_AB_0 @ u)
        F_bushing  = (self.F0 + Force_raid + Force_amor) * u

        draid = self.dico_search_aug(self.kx_dep, self.kx_dF, Norm_AB- self.L0)
        damor = self.dico_search_aug(self.cx_dep, self.cx_dF, Proj_dAB_u)

        d_F_raid_x  = self.k * ((1 - self.L0) * I_3 + self.L0 * u @ u.T)
        d_F_amor_x  = self.c * (u @ d_AB_0.T - Proj_dAB_u * I_3) @ (I_3 - u @ u.T) / Norm_AB
        d_F_amor_dx = self.c * u @ u.T
        d_F_q1      = (d_F_raid_x + d_F_amor_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q1 + d_F_amor_x @ d_dAB_q1
        d_F_dq1     = d_F_amor_dx @ d_AB_q1
        # Jacobian virtual power
        P1_q1  = self.virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + self.jac_psi_f_3D( F_bushing, zer3, GP_Rs1)

        P1_dq1 = self.virtual_power( d_F_dq1, zer37, q1, GP_Rs1)
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        matrices.jac_dq[self.ind_q1_q1] += P1_dq1
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from SpringDashpot_F_1sFix (dynamic) for static solver.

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
        # Solid 1
        q1    = y[ind_q1]
        # Solid 2
        GP_Rs1 = self.GP_Rs1
        # Position and Velocity term d_AB
        AB_0       = self.OP_R0 - self.position(q1, GP_Rs1)
        Norm_AB    = np.linalg.norm(AB_0)
        u          = AB_0 / Norm_AB

        d_AB_q1  = - self.psi_v_3D(q1,  GP_Rs1)
        # Bushing force
        Force_raid = self.interpol_aug(self.k_dep, self.k_F, Norm_AB - self.L0)
        F_bushing  = (self.F0 + Force_raid) * u

        draid      = self.dico_search_aug(self.kx_dep, self.kx_dF, Norm_AB- self.L0)

        d_F_raid_x  = self.k * ((1 - self.L0) * I_3 + self.L0 * u @ u.T)
        d_F_q1      = (d_F_raid_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q1
        # Jacobian virtual power
        P1     = self.virtual_power( F_bushing, zer3, q1, GP_Rs1)
        P1_q1  = self.virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + self.jac_psi_f_3D( F_bushing, zer3, GP_Rs1)
        # Matrix assembly
        matrices.B[ind_q1]                += P1
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        return matrices

    def newmark(self, t, y, lamb, matrices):                                    # Pas défini
        """
        Terms from SpringDashpot_F_1sFix (dynamic) for newmark solver.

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
        # Solid 1
        q1  = y[ind_q1]
        dq1 = y[ind_dq1]

        GP_Rs1 = self.GP_Rs1

        # Position and Velocity term d_AB
        AB_0    = self.OP_R0 - self.position(q1, GP_Rs1)
        Norm_AB = np.linalg.norm(AB_0)
        d_AB_0  = - self.velocity(q1, dq1, GP_Rs1)
        u       = AB_0 / Norm_AB
        Proj_dAB_u = d_AB_0 @ u
        # Jacobian of elongation
        d_AB_q1  = - self.psi_v_3D(q1,  GP_Rs1)
        d_dAB_q1 = - self.jac_psi_a_3D(dq1, GP_Rs1)
        # Bushing force
        Force_raid = self.interpol_aug(self.k_dep, self.k_F, Norm_AB - self.L0)
        Force_amor = self.interpol_aug(self.c_dep, self.c_F, d_AB_0 @ u)
        F_bushing  = (self.F0 + Force_raid + Force_amor) * u
        # Jacobian of forces
        draid = self.dico_search_aug(self.kx_dep, self.kx_dF, Norm_AB- self.L0)
        damor = self.dico_search_aug(self.cx_dep, self.cx_dF, Proj_dAB_u)

        d_F_raid_x  = self.k * ((1 - self.L0) * I_3 + self.L0 * u @ u.T)
        d_F_amor_x  = self.c * (u @ d_AB_0.T - Proj_dAB_u * I_3) @ (I_3 - u @ u.T) / Norm_AB
        d_F_amor_dx = self.c * u @ u.T
        d_F_q1      = (d_F_raid_x + d_F_amor_x + self.F0 * (I_3 - u @ u.T)) @ d_AB_q1 + d_F_amor_x @ d_dAB_q1
        d_F_dq1     = d_F_amor_dx @ d_AB_q1
        # Virtual power
        P1 = self.virtual_power( F_bushing, zer3, q1, GP_Rs1)
        # Jacobian virtual power
        P1_q1  = self.virtual_power( d_F_q1, zer37, q1, GP_Rs1) \
            + self.jac_psi_f_3D( F_bushing, zer3, GP_Rs1)

        P1_dq1 = self.virtual_power( d_F_dq1, zer37, q1, GP_Rs1)
        # Matrix assembly
        matrices.B[ind_q1]                += P1
        matrices.jac_q[self.ind_q1_q1]  += P1_q1
        matrices.jac_dq[self.ind_q1_q1] += P1_dq1
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = SpringDashpotNL_F_1sFix()
        i._copy(self)
        i.ind_c   = self.ind_c

        i.GP_Rs1  = self.GP_Rs1

        i.ind_q2  = self.ind_q2
        i.ind_dq2 = self.ind_dq2
        i.GP_Rs2  = self.GP_Rs2

        i.k_dep   = self.k_dep.copy()
        i.k_F     = self.k_F.copy()
        i.k_dF    = self.k_dF.copy()

        i.c_dep   = self.c_dep.copy()
        i.c_F     = self.c_F.copy()
        i.c_dF    = self.c_dF.copy()

        i.L0     = self.L0
        i.F0     = self.F0

        i.ind_q1_q1 = self.ind_q1_q1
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

        s += ".k.x_dep  = {}\n".format(self.k_dep)
        s += ".k.x_F  = {}\n".format(self.k_F)
        s += ".k.x_dF  = {}\n".format(self.k_dF)

        s += ".c.x_dep  = {}\n".format(self.c_dep)
        s += ".c.x_F  = {}\n".format(self.c_F)
        s += ".c.x_dF  = {}\n".format(self.c_dF)

        s += ".L0 = {}\n".format(self.L0)
        s += ".F0 = {}\n".format(self.F0)

        s += ".c.ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        return s
