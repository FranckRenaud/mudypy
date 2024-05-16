# -*- coding: utf-8 -*-
"""
Created on Tue Mar  26 19:44:00 2024

@author: debarbouillea
"""

import numpy as np
from .._utils3D import zer3, zer33, transformation_v_3D, transformation_a_3D, \
    velocity, position, quat_product, quat_minus, khi_1, \
    jac_transformation_a_3D, jac_transformation_f_3D, quat_plus, rotation_inv
from .._interaction3D import Interaction


class Embedding_1sFix(Interaction):
    """
    DocString.

    to complete
    """

    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=zer3.copy(), R_R0L=zer33.copy()):
        super().__init__()
        # Number of contraints equations
        self.n_c = 6
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F

        self.OP_R0 = OP_R0
        self.qs0l0 = rotation_inv(R_R0L)
        # Parameters set by the ._build() method
        self.GP_Rs1 = []
        self.qs1l1  = []

        self.bmgt_2xiw0 = 0
        self.bmgt_w02 = 0

    def _build(self, solids, param):
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.qs1l1 = f.p
        self.ind_q1 = s.ind_q
        self.ind_dq1 = s.ind_dq
        self.GP_Rs1 = f.position
        self.bmgt_2xiw0 = 2 * param.bmgt_xi * param.bmgt_w0
        self.bmgt_w02 = param.bmgt_w0 ** 2

    def fun(self, t, y, matrices):
        """
        Complete the term B,C and D of matrices to the multibody model.

        B for the dynamic term and C, D for kinematic.
        [A  C.T].[d2y   ] = [B]
        [C  0  ] [Lambda]   [D]
        Lambda : Lagrange multiplier
        d2y    : second derivation of state vector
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
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        ind_q1 = self.ind_q1[:7]
        q     = y[ind_q1]
        dq    = y[self.ind_dq1[:7]]

        GP_Rs1 = self.GP_Rs1
        ind_c = self.ind_c[:3]

        # Translations :
        # Acceleration terms
        Ca = - transformation_v_3D(q, GP_Rs1)
        Da =   transformation_a_3D(dq, GP_Rs1) @ dq
        # Position and Velocity term d_AB
        AB   = self.OP_R0 - position(q, GP_Rs1)
        d_AB =            - velocity(q, dq, GP_Rs1)

        # Matrix assembly
        matrices.C[np.ix_(ind_c, ind_q1)] = Ca
        matrices.D[ind_c] = Da - self.bmgt_2xiw0 * d_AB - self.bmgt_w02 * AB

        # Rotations :
        ind_c = self.ind_c[3:]
        p0l1  = quat_product( q[3:], self.qs1l1) - self.qs0l0
        dp0l1 = quat_product(dq[3:], self.qs1l1)
        Ca    = quat_minus(self.qs1l1)

        matrices.C[np.ix_(ind_c, ind_q1[3:])] = Ca[1:]
        matrices.D[ind_c] = - self.bmgt_2xiw0 * dp0l1[1:] - self.bmgt_w02 * p0l1[1:]
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, matrices):
        """
        Jacobian of terms B, C and D to the multibody model.

        F for dynamic temr B and G, H, I for kinematic term C and D.
        F = [d(B           )/d(y) | d(B)/d(dy) ]
        G = [d(C.T * Lambda)/d(y) | 0          ]
        H = [d(C * d2y     )/d(y) | 0          ]
        I = [d(D           )/d(y) | d(D)/d(dy) ]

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
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_c  = self.ind_c[:3]

        q   = y[ind_q1]
        dq  = y[ind_dq1]
        d2p = matrices.Y[ind_q1[3:]]
        lamb = matrices.Lambda[ind_c]

        GP_Rs1 = self.GP_Rs1

        # Translations :
        # Acceleration terms
        Cat      = - transformation_v_3D(q, GP_Rs1)
        TF_v_q =   transformation_v_3D(dq, GP_Rs1)
        TF_v_q[:,:3] = 0
        TF_a_q =   transformation_a_3D(dq, GP_Rs1) + jac_transformation_a_3D(dq, GP_Rs1)

        # Matrix assembly
        matrices.G[np.ix_(ind_q1, ind_q1)]    -= jac_transformation_f_3D(lamb, zer3.copy(), GP_Rs1)
        matrices.H[np.ix_(ind_c, ind_q1[3:])] = - khi_1(d2p, GP_Rs1)
        matrices.I[np.ix_(ind_c, ind_q1)]     = self.bmgt_2xiw0 * TF_v_q - self.bmgt_w02 * Cat
        matrices.I[np.ix_(ind_c, ind_dq1)]    = TF_a_q - self.bmgt_2xiw0 * Cat

        # Rotations :
        ind_c = self.ind_c[3:]
        lamb  = matrices.Lambda[ind_c]
        Car    = quat_minus(self.qs1l1)

        matrices.I[np.ix_(ind_c, ind_q1[3:])]  = -self.bmgt_w02 * Car[1:]
        matrices.I[np.ix_(ind_c, ind_dq1[3:])] = -self.bmgt_2xiw0 * Car[1:]
        return matrices

    def Static(self, y, matrices):
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        ind_q1  = self.ind_q1[:7]
        ind_c  = self.ind_c

        q  = y[ind_q1]
        GP_Rs1 = self.GP_Rs1

        ind_c = self.ind_c[:3]
        Lamb = y[ind_c + matrices.N]

        # Acceleration terms
        Ca = - transformation_v_3D(q, GP_Rs1)
        AB   = self.OP_R0 - position(q, GP_Rs1)

        # Matrix assembly
        matrices.A[np.ix_(ind_q1, ind_q1)] -= jac_transformation_f_3D(Lamb, zer3.copy(), GP_Rs1)
        matrices.C[np.ix_(ind_c, ind_q1)]  = Ca
        matrices.B[ind_q1] += Ca.T @ Lamb
        matrices.D[ind_c] = AB

        # Rotations :
        ind_c = self.ind_c[3:]
        Lamb = y[ind_c]

        p0l1  = quat_product( q[3:], self.qs1l1) - self.qs0l0
        Ca    = quat_minus(self.qs1l1)

        # Matrix assembly
        matrices.C[np.ix_(ind_c, ind_q1[3:])]  = Ca[1:]
        matrices.B[ind_q1[3:]] += Ca[1:].T @ Lamb
        matrices.D[ind_c] = p0l1[1:]
        return matrices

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
        i = Embedding_1sFix()
        i._copy(self)
        i.ind_c      = self.ind_c
        i.OP_R0      = self.OP_R0
        i.qs0l0      = self.qs0l0
        i.bmgt_2xiw0 = self.bmgt_2xiw0
        i.bmgt_w02   = self.bmgt_w02

        i.GP_Rs1  = self.GP_Rs1
        i.qs1l1      = self.qs1l1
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
        s += ".OP_R0 \t = {}\n".format(self.OP_R0)
        s += ".qs0l0 \t = {}\n".format(self.qs0l0)

        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)
        s += ".qs1l1 \t = {}\n".format(self.qs1l1)

        s += ".bmgt_2xiw0 \t = {}\n".format(self.bmgt_2xiw0)
        s += ".bmgt_w02  = {}\n".format(self.bmgt_w02)
        return s


class Embedding_2s(Interaction):
    """
    DocString.

    to complete
    """
    def __init__(self, tag_S=["tag_S1", "tag_S2"],
                 tag_F=["tag_F1", "tag_F2"], OP_R0=zer3.copy()):
        super().__init__()
        # Number of contraints equations
        self.n_c = 6
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Parameters set by the ._build() method
        self.GP_Rs1 = []
        self.qs1l1  = []

        self.ind_q2  = []
        self.ind_dq2 = []
        self.GP_Rs2  = []
        self.qs2l2   = []

        self.bmgt_2xiw0 = 0
        self.bmgt_w02 = 0

    def _build(self, solids, param):
        # solide 1
        s1 = solids[self.tag_S[0]]
        f1 = s1.frames[self.tag_F[0]]
        self.qs1l1 = f1.p
        self.ind_q1 = s1.ind_q
        self.ind_dq1 = s1.ind_dq
        self.GP_Rs1 = f1.position
        # solide 2
        s2 = solids[self.tag_S[1]]
        f2 = s2.frames[self.tag_F[1]]
        self.qs2l2 = f2.p
        self.ind_q2 = s2.ind_q
        self.ind_dq2 = s2.ind_dq
        self.GP_Rs2 = f2.position

        self.bmgt_2xiw0 = 2 * param.bmgt_xi * param.bmgt_w0
        self.bmgt_w02 = param.bmgt_w0 ** 2

    def fun(self, t, y, matrices):
        """
        Complete the term B,C and D of matrices to the multibody model.

        B for the dynamic term and C, D for kinematic.
        [A  C.T].[d2y   ] = [B]
        [C  0  ] [Lambda]   [D]
        Lambda : Lagrange multiplier
        d2y    : second derivation of state vector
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
        matrices : TYPE
            DESCRIPTION.

        """
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S1
        # with B the point defined by tag_F in Solid tag_S2
        ind_q1 = self.ind_q1[:7]
        ind_q2 = self.ind_q2[:7]
        ind_c  = self.ind_c[:3]

        q1  = y[ind_q1]
        dq1 = y[self.ind_dq1[:7]]
        q2  = y[ind_q2]
        dq2 = y[self.ind_dq2[:7]]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Translations :
        # Acceleration terms
        Ca = - transformation_v_3D(q1, GP_Rs1)
        Da =   transformation_a_3D(dq1, GP_Rs1) @ dq1
        Cb =   transformation_v_3D(q2, GP_Rs2)
        Db = - transformation_a_3D(dq2, GP_Rs2) @ dq2

        # Velocity term d_AB
        d_AB1 = - velocity(q1, dq1, GP_Rs1)
        d_AB2 = - velocity(q2, dq2, GP_Rs2)

        # Position term AB
        AB1 = - position(q1, GP_Rs1)
        AB2 = - position(q2, GP_Rs2)

        # Matrix assembly
        matrices.C[np.ix_(ind_c, ind_q1)] = Ca.copy()
        matrices.C[np.ix_(ind_c, ind_q2)] = Cb.copy()
        matrices.D[ind_c] = Da.copy() + Db + self.bmgt_2xiw0 * (d_AB2 - d_AB1) + self.bmgt_w02 * (AB2 - AB1)

        # Rotations :
        ind_c = self.ind_c[3:]
        p1    = q1[3:]
        p2    = q2[3:]
        dp1   = dq1[3:]
        dp2   = dq2[3:]

        Ca   = - quat_minus(self.qs1l1)
        Cb   =   quat_minus(self.qs2l2)

        matrices.C[np.ix_(ind_c, ind_q1[3:])] = Ca[1:,:]
        matrices.C[np.ix_(ind_c, ind_q2[3:])] = Cb[1:,:]
        matrices.D[ind_c] = - self.bmgt_2xiw0 * (Cb[1:,:] @ dp2 + Ca[1:,:] @ dp1) - self.bmgt_w02 * (Cb[1:,:] @ p2 + Ca[1:,:] @ p1)
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, matrices):
        """
        Jacobian of terms B, C and D to the multibody model.

        F for dynamic temr B and G, H, I for kinematic term C and D.
        F = [d(B           )/d(y) | d(B)/d(dy) ]
        G = [d(C.T * Lambda)/d(y) | 0          ]
        H = [d(C * d2y     )/d(y) | 0          ]
        I = [d(D           )/d(y) | d(D)/d(dy) ]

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
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        ind_c   = self.ind_c[:3]

        q1   = y[ind_q1]
        dq1  = y[ind_dq1]
        d2q1 = matrices.Y[ind_q1[3:]]
        q2   = y[ind_q2]
        dq2  = y[ind_dq2]
        d2q2 = matrices.Y[ind_q2[3:]]
        lamb = matrices.Lambda[ind_c]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Acceleration terms
        Cat     = - transformation_v_3D(q1, GP_Rs1)
        TF_v_q1 =   transformation_v_3D(dq1, GP_Rs1)
        TF_v_q1[:,:3] = 0
        TF_a_q1 =   transformation_a_3D(dq1, GP_Rs1) + jac_transformation_a_3D(dq1, GP_Rs1)

        Cbt     =   transformation_v_3D(q2, GP_Rs2)
        TF_v_q2 = - transformation_v_3D(dq2, GP_Rs2)
        TF_v_q2[:,:3] = 0
        TF_a_q2 = - transformation_a_3D(dq2, GP_Rs2) - jac_transformation_a_3D(dq2, GP_Rs2)

        # Matrix assembly
        matrices.G[np.ix_(ind_q1, ind_q1)]   += - jac_transformation_f_3D(lamb, zer3.copy(), GP_Rs1)
        matrices.G[np.ix_(ind_q2, ind_q2)]   +=   jac_transformation_f_3D(lamb, zer3.copy(), GP_Rs2)
        matrices.H[np.ix_(ind_c, ind_q1[3:])] = - khi_1(d2q1, GP_Rs1)
        matrices.H[np.ix_(ind_c, ind_q2[3:])] =   khi_1(d2q2, GP_Rs2)
        matrices.I[np.ix_(ind_c, ind_q1)]     = self.bmgt_2xiw0 * TF_v_q1 - self.bmgt_w02 * Cat
        matrices.I[np.ix_(ind_c, ind_q2)]     = self.bmgt_2xiw0 * TF_v_q2 - self.bmgt_w02 * Cbt
        matrices.I[np.ix_(ind_c, ind_dq1)]    = TF_a_q1 - self.bmgt_2xiw0 * Cat
        matrices.I[np.ix_(ind_c, ind_dq2)]    = TF_a_q2 - self.bmgt_2xiw0 * Cbt

        # Rotations :
        ind_c  = self.ind_c[3:]
        ind_p1 = ind_q1[3:]
        ind_p2 = ind_q2[3:]
        lamb = matrices.Lambda[ind_c]
        lamb_comp     = np.zeros(4)
        lamb_comp[1:] = lamb

        Car   = - quat_minus(self.qs1l1)
        Cbr   =   quat_minus(self.qs2l2)

        matrices.I[np.ix_(ind_c,  ind_p1)]  = - self.bmgt_w02 * Car[1:, :]
        matrices.I[np.ix_(ind_c,  ind_p2)]  = - self.bmgt_w02 * Cbr[1:, :]
        matrices.I[np.ix_(ind_c,  ind_dq1[3:])] =  - self.bmgt_2xiw0 * Car[1:, :]
        matrices.I[np.ix_(ind_c,  ind_dq2[3:])] =  - self.bmgt_2xiw0 * Cbr[1:, :]
        return matrices


    def Static(self, y, matrices):
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        ind_q1  = self.ind_q1[:7]
        ind_q2 = self.ind_q2[:7]
        ind_c  = self.ind_c

        q1  = y[ind_q1]
        q2  = y[ind_q2]
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        ind_c = self.ind_c[:3]
        Lamb = y[ind_c + matrices.N]

        # Acceleration terms
        Ca = - transformation_v_3D(q1, GP_Rs1)
        Cb =   transformation_v_3D(q2, GP_Rs2)

        # Position term AB
        AB = position(q2, GP_Rs2) - position(q1, GP_Rs1)

        # Matrix assembly
        matrices.A[np.ix_(ind_q1, ind_q1)] -= jac_transformation_f_3D(Lamb, zer3.copy(), GP_Rs1)
        matrices.A[np.ix_(ind_q2, ind_q2)] += jac_transformation_f_3D(Lamb, zer3.copy(), GP_Rs2)
        matrices.C[np.ix_(ind_c, ind_q1)] = Ca
        matrices.C[np.ix_(ind_c, ind_q2)] = Cb
        matrices.B[ind_q1] += Ca.T @ Lamb
        matrices.B[ind_q2] += Cb.T @ Lamb
        matrices.D[ind_c] = AB

        # Rotations :
        ind_c = self.ind_c[3:]
        p1    = q1[3:]
        p2    = q2[3:]
        Lamb  = y[ind_c]

        Ca   = - quat_minus(self.qs1l1)
        Cb   =   quat_minus(self.qs2l2)

        # Matrix assembly
        matrices.C[np.ix_(ind_c, ind_q1[3:])]  = Ca[1:]
        matrices.C[np.ix_(ind_c, ind_q2[3:])]  = Cb[1:]
        matrices.B[ind_q1[3:]] += Ca[1:].T @ Lamb
        matrices.B[ind_q2[3:]] += Cb[1:].T @ Lamb
        matrices.D[ind_c] = Cb[1:,:] @ p2 + Ca[1:,:] @ p1
        return matrices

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
        i = Embedding_2s()
        i._copy(self)
        i.ind_c      = self.ind_c
        i.bmgt_2xiw0 = self.bmgt_2xiw0
        i.bmgt_w02   = self.bmgt_w02

        i.GP_Rs1  = self.GP_Rs1
        i.qs1l1      = self.qs1l1

        i.ind_q2  = self.ind_q2
        i.ind_dq2 = self.ind_dq2
        i.GP_Rs2  = self.GP_Rs2
        i.qs2l2      = self.qs2l2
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
        return s
