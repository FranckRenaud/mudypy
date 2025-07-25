# -*- coding: utf-8 -*-
"""
Created on Tue Mar  26 19:44:00 2024

@author: F. Renaud and A. Débarbouillé
"""

import numpy as np
from .._utils3D import zer3, transformation_v_3D, transformation_a_3D,   \
    velocity, position, jac_transformation_f_3D, khi_2, jac_transformation_a_3D
from ..._common import _Interaction


class Equidistance_1sFix(_Interaction):
    """
    DocString.

    to complete
    """

    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=zer3.copy(), dist=0):
        super().__init__()
        # Number of contraints equations
        self.n_c = 1
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Position of ball center in the galilean frame
        self.OP_R0 = OP_R0
        self.dist2 = dist**2
        # Parameters set by the ._build() method
        self.GP_Rs1 = []
        self.bmgt_2xiw0 = 0
        self.bmgt_w02 = 0

    def _build(self, solids, param):
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.ind_q1  = s.ind_q
        self.ind_dq1 = s.ind_dq
        self.GP_Rs1  = f.position
        self.bmgt_2xiw0 = 2 * param.bmgt_xi * param.bmgt_w0
        self.bmgt_w02   = param.bmgt_w0 ** 2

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
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_c = self.ind_c

        q1     = y[ind_q1]
        dq1    = y[ind_dq1]
        dp1    = y[ind_dq1[3:]]

        GP_Rs1 = self.GP_Rs1

        # Position and Velocity term d_AB
        AB   = position(q1, GP_Rs1) - self.OP_R0
        d_AB = velocity(q1, dq1, GP_Rs1)
        # Residu
        r   = (AB @ AB)**0.5
        dr = AB @ d_AB / r
        # Acceleration terms
        C1 = AB @ transformation_v_3D(q1, GP_Rs1) / r
        D  = (AB @ khi_2(dp1, GP_Rs1) @ dp1 + d_AB @ d_AB - dr**2) / r
        W  = self.bmgt_2xiw0 * dr + self.bmgt_w02 * (r - self.dist2**0.5)

        # Matrix assembly
        matrices.C[np.ix_(ind_c, ind_q1)] = C1
        matrices.D[ind_c]                 = - D - W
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
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_c  = self.ind_c
        q1      = y[ind_q1]
        dq1     = y[ind_dq1]
        dp1     = dq1[3:]

        d2q1    = matrices.Y[ind_q1]
        lamb   = matrices.Lambda[ind_c]
        GP_Rs1  = self.GP_Rs1

        # Position and Velocity term d_AB
        AB   = position(q1, GP_Rs1) - self.OP_R0
        d_AB = velocity(q1, dq1, GP_Rs1)
        # Acceleration terms
        AB_q            = transformation_v_3D(q1, GP_Rs1)
        d2_AB_dq        = jac_transformation_a_3D(dq1, GP_Rs1)
        D2_AB_q         = jac_transformation_a_3D(d2q1, GP_Rs1)

        # Residu
        r   = (AB @ AB)**0.5
        dr  = AB @ d_AB / r
        ddr = (AB @ khi_2(dp1, GP_Rs1) @ dp1 + d_AB @ d_AB - dr**2) / r

        C1  = (AB @ AB_q / r)
        C1.shape = (1, 7)
        dg_q = (d_AB @ AB_q + AB @ d2_AB_dq - dr * C1) / r
        D_q = (2 * d_AB @ d2_AB_dq + (khi_2(dp1, GP_Rs1) @ dp1).T @ AB_q
               - 2 * dr * dg_q - ddr * C1) / r

        # Matrix assembly
        matrices.G[np.ix_(ind_q1, ind_q1)] += lamb * ( AB_q.T @ AB_q
                    + jac_transformation_f_3D(AB, zer3.copy(), GP_Rs1)
                    - C1.T @ C1) / r
        matrices.H[np.ix_(ind_c, ind_q1)]  = ((AB_q @ d2q1).T @ AB_q
                + AB.T @ D2_AB_q - C1 @ d2q1 * C1) / r
        matrices.I[np.ix_(ind_c, ind_q1)]  = - self.bmgt_w02 * C1 - self.bmgt_2xiw0 * dg_q - D_q
        matrices.I[np.ix_(ind_c, ind_dq1)] = - self.bmgt_2xiw0 * C1 - 2 * dg_q
        return matrices


    def Static(self, y, lamb, matrices):
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        ind_q1  = self.ind_q1[:7]
        ind_c  = self.ind_c

        q  = y[ind_q1]
        lamb_ = lamb[ind_c]

        GP_Rs1 = self.GP_Rs1

        AB   = position(q, GP_Rs1) - self.OP_R0
        AB_q = transformation_v_3D(q, GP_Rs1)
        # Residu
        r   = (AB @ AB)**0.5
        C1  = (AB @ AB_q / r)

        # Matrix assembly
        matrices.C[np.ix_(ind_c, ind_q1)]  = C1
        matrices.B[ind_q1] -= C1.T * lamb_
        matrices.D[ind_c] = r - self.dist2**0.5
        C1.shape = (1, 7)
        matrices.A[np.ix_(ind_q1, ind_q1)] -= lamb * ( AB_q.T @ AB_q
                    + jac_transformation_f_3D(AB, zer3.copy(), GP_Rs1)
                                - C1.T @ C1) / r
        return matrices

    def Newmark(self, t, y, lamb, matrices):
        return self.Static(y, lamb, matrices)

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
        i = Equidistance_1sFix()
        i._copy(self)
        i.ind_c      = self.ind_c
        i.OP_R0      = self.OP_R0
        i.dist2      = self.dist2
        i.bmgt_2xiw0 = self.bmgt_2xiw0
        i.bmgt_w02   = self.bmgt_w02

        i.GP_Rs1  = self.GP_Rs1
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
        s += ".dist2 \t = {}\n".format(self.dist2)

        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)

        s += ".bmgt_2xiw0 \t = {}\n".format(self.bmgt_2xiw0)
        s += ".bmgt_w02  = {}\n".format(self.bmgt_w02)
        return s


class Equidistance_2s(_Interaction):
    """
    DocString.

    to complete
    """
    def __init__(self, tag_S=["tag_S1", "tag_S2"],
                 tag_F=["tag_F1", "tag_F2"], OP_R0=zer3.copy(), dist=0):
        super().__init__()
        # Number of contraints equations
        self.n_c = 1
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        self.dist2 = dist**2
        # Parameters set by the ._build() method
        self.GP_Rs1 = []

        self.ind_q2  = []
        self.ind_dq2 = []
        self.GP_Rs2  = []

        self.bmgt_2xiw0 = 0
        self.bmgt_w02   = 0

    def _build(self, solids, param):
        # solide 1
        s1 = solids[self.tag_S[0]]
        f1 = s1.frames[self.tag_F[0]]
        self.ind_q1 = s1.ind_q
        self.ind_dq1 = s1.ind_dq
        self.GP_Rs1 = f1.position
        # solide 2
        s2 = solids[self.tag_S[1]]
        f2 = s2.frames[self.tag_F[1]]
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
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        ind_q1 = self.ind_q1[:7]
        ind_q2 = self.ind_q2[:7]
        ind_c = self.ind_c

        q1 = y[ind_q1]
        q2 = y[ind_q2]
        dq1 = y[self.ind_dq1[:7]]
        dq2 = y[self.ind_dq2[:7]]
        dp1 = dq1[3:]
        dp2 = dq2[3:]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Position and Velocity term d_AB
        AB   = position(q2, GP_Rs2) - position(q1, GP_Rs1)
        d_AB = velocity(q2, dq2, GP_Rs2) - velocity(q1, dq1, GP_Rs1)
        # Acceleration terms
        C1 = -2 * AB @ transformation_v_3D(q1, GP_Rs1)
        C2 =  2 * AB @ transformation_v_3D(q2, GP_Rs2)
        D  =  2 * (AB @ (khi_2(dp2, GP_Rs2) @ dp2
                       - khi_2(dp1, GP_Rs1) @ dp1) + d_AB @ d_AB)
        W  = self.bmgt_2xiw0 * 2 * AB @ d_AB + self.bmgt_w02 * (AB @ AB - self.dist2)

        # Matrix assembly
        matrices.C[np.ix_(ind_c, ind_q1)] = C1
        matrices.C[np.ix_(ind_c, ind_q2)] = C2
        matrices.D[ind_c]                 = - D - W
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
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        ind_q1  = self.ind_q1[:7]
        ind_q2  = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        ind_c   = self.ind_c

        q1  = y[ind_q1]
        q2  = y[ind_q2]
        dq1 = y[ind_dq1]
        dq2 = y[ind_dq2]
        dp1 = y[ind_dq1[3:]]
        dp2 = y[ind_dq2[3:]]

        d2q1   = matrices.Y[ind_q1]
        d2q2   = matrices.Y[ind_q2]
        lamb   = matrices.Lambda[ind_c]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        # Position and Velocity term d_AB
        AB   = position(q2, GP_Rs2)      - position(q1, GP_Rs1)
        d_AB = velocity(q2, dq2, GP_Rs2) - velocity(q1, dq1, GP_Rs1)
        # Acceleration terms
        AB_q1            = - transformation_v_3D(q1, GP_Rs1)
        d2_AB_dq1        = - jac_transformation_a_3D(dq1, GP_Rs1)
        d2_AB_q1         = - jac_transformation_a_3D(d2q1, GP_Rs1)

        AB_q2            = transformation_v_3D(q2, GP_Rs2)
        d2_AB_dq2        = jac_transformation_a_3D(dq2, GP_Rs2)
        d2_AB_q2         = jac_transformation_a_3D(d2q2, GP_Rs2)

        C1    = 2 * AB @ AB_q1
        C2    = 2 * AB @ AB_q2
        D     = khi_2(dp2, GP_Rs2) @ dp2 - khi_2(dp1, GP_Rs1) @ dp1
        dg_q1 = 2 * (AB @ d2_AB_dq1 + d_AB @ AB_q1)
        dg_q2 = 2 * (AB @ d2_AB_dq2 + d_AB @ AB_q2)
        jD3   = AB_q2 @ d2q2 + AB_q1 @ d2q1
        D_q1  = 2 * D.T @ AB_q1 + 4 * d_AB @ d2_AB_dq1
        D_q2  = 2 * D.T @ AB_q2 + 4 * d_AB @ d2_AB_dq2

        # Matrix assembly
        matrices.G[np.ix_(ind_q1, ind_q1)] += 2 * lamb * ( AB_q1.T @ AB_q1 - jac_transformation_f_3D(AB, zer3.copy(), GP_Rs1))
        matrices.G[np.ix_(ind_q1, ind_q2)] += 2 * lamb * AB_q1.T @ AB_q2
        matrices.G[np.ix_(ind_q2, ind_q1)] += 2 * lamb * AB_q2.T @ AB_q1
        matrices.G[np.ix_(ind_q2, ind_q2)] += 2 * lamb * ( AB_q2.T @ AB_q2 + jac_transformation_f_3D(AB, zer3.copy(), GP_Rs2))

        matrices.H[np.ix_(ind_c, ind_q1)]  = 2 * jD3.T @ AB_q1 + 2 * AB.T @ d2_AB_q1
        matrices.H[np.ix_(ind_c, ind_q2)]  = 2 * jD3.T @ AB_q2 + 2 * AB.T @ d2_AB_q2

        matrices.I[np.ix_(ind_c, ind_q1)]  = - self.bmgt_w02 * C1 - self.bmgt_2xiw0 * dg_q1 - D_q1
        matrices.I[np.ix_(ind_c, ind_q2)]  = - self.bmgt_w02 * C2 - self.bmgt_2xiw0 * dg_q2 - D_q2
        matrices.I[np.ix_(ind_c, ind_dq1)] = - self.bmgt_2xiw0 * C1 - 2 * dg_q1
        matrices.I[np.ix_(ind_c, ind_dq2)] = - self.bmgt_2xiw0 * C2 - 2 * dg_q2
        return matrices

    def Static(self, y, lamb, matrices):
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S[1]
        # with B the point defined by tag_F in Solid tag_S[2]
        ind_q1 = self.ind_q1[:7]
        ind_q2 = self.ind_q2[:7]
        ind_c  = self.ind_c

        q1  = y[ind_q1]
        q2  = y[ind_q2]
        lamb_ = lamb[ind_c]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

        AB = position(q2, GP_Rs2) - position(q1, GP_Rs1)
        Ca = -2 * AB @ transformation_v_3D(q1, GP_Rs1)
        Cb =  2 * AB @ transformation_v_3D(q2, GP_Rs2)
        Tf_v_3D_q1          = transformation_v_3D(q1, GP_Rs1)
        Tf_v_3D_q2          = transformation_v_3D(q2, GP_Rs2)

        # Matrix assembly
        matrices.A[np.ix_(ind_q1, ind_q1)] -= 2 * lamb_ * ( Tf_v_3D_q1.T @ Tf_v_3D_q1 - jac_transformation_f_3D(AB, zer3.copy(), GP_Rs1))
        matrices.A[np.ix_(ind_q2, ind_q2)] -= 2 * lamb_ * ( Tf_v_3D_q2.T @ Tf_v_3D_q2 + jac_transformation_f_3D(AB, zer3.copy(), GP_Rs2))
        matrices.C[np.ix_(ind_c, ind_q1)] = Ca
        matrices.C[np.ix_(ind_c, ind_q2)] = Cb
        matrices.B[ind_q1] -= Ca * lamb_
        matrices.B[ind_q2] -= Cb * lamb_
        matrices.D[ind_c] = AB @ AB - self.dist2
        return matrices

    def Newmark(self, t, y, lamb, matrices):
        return self.Static(y, lamb, matrices)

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
        i = Equidistance_2s()
        i._copy(self)
        i.ind_c      = self.ind_c
        i.bmgt_2xiw0 = self.bmgt_2xiw0
        i.bmgt_w02   = self.bmgt_w02
        i.dist2      = self.dist2

        i.GP_Rs1  = self.GP_Rs1

        i.ind_q2  = self.ind_q2
        i.ind_dq2 = self.ind_dq2
        i.GP_Rs2  = self.GP_Rs2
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
        s += ".dist2 \t = {}\n".format(self.dist2)

        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)

        s += ".ind_q2 \t = {}\n".format(self.ind_q2)
        s += ".ind_dq2  = {}\n".format(self.ind_dq2)
        s += ".GP_Rs2  = {}\n".format(self.GP_Rs2)
        return s
