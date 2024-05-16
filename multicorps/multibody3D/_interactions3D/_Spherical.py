# -*- coding: utf-8 -*-
"""
Created on Wed Feb  7 15:04:04 2024

@author: mathe
"""

import numpy as np
from .._utils3D import zer3, transformation_v_3D, transformation_a_3D,  \
    velocity, position, khi_1, jac_transformation_f_3D, jac_transformation_a_3D
from .._interaction3D import Interaction


class Spherical_1sFix(Interaction):
    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=zer3.copy()):
        super().__init__()
        # Number of contraints equations
        self.n_c = 3
        self.ind_c  = []
        # Une rotule peut avoir une rotation dans tous les sens
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Position of ball center in the galilean frame
        self.OP_R0 = OP_R0
        # Parameters set by the ._build() method
        self.GP_Rs1  = []
        self.bmgt_2xiw0 = 0
        self.bmgt_w02   = 0

    def _build(self, solids, param):
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.ind_q1 = s.ind_q
        self.ind_dq1 = s.ind_dq
        self.GP_Rs1 = f.position
        self.bmgt_2xiw0 = 2 * param.bmgt_xi * param.bmgt_w0
        self.bmgt_w02 = param.bmgt_w0 ** 2

    def fun(self, t, y, matrices):
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        ind_q1  = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_c  = self.ind_c

        q  = y[ind_q1]
        dq = y[ind_dq1]

        GP_Rs1 = self.GP_Rs1

        # Acceleration terms
        Ca = - transformation_v_3D(q, GP_Rs1)
        Da =   transformation_a_3D(dq, GP_Rs1) @ dq
        # Position and Velocity term d_AB
        AB   = self.OP_R0 - position(q, GP_Rs1)
        d_AB =            - velocity(q, dq, GP_Rs1)

        # Matrix assembly
        matrices.C[np.ix_(ind_c, ind_q1)] = Ca
        matrices.D[ind_c] = Da - self.bmgt_2xiw0 * d_AB - self.bmgt_w02 * AB
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, matrices):
        """
        Jacobian of constrains terms.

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
        ind_c  = self.ind_c

        q   = y[ind_q1]
        dq  = y[ind_dq1]
        d2p = matrices.Y[ind_q1[3:]]
        lamb = matrices.Lambda[ind_c]

        GP_Rs1 = self.GP_Rs1

        # Acceleration terms
        C      = - transformation_v_3D(q, GP_Rs1)
        TF_v_q =   transformation_v_3D(dq, GP_Rs1)
        TF_v_q[:,:3] = 0
        TF_a_q =   transformation_a_3D(dq, GP_Rs1) + jac_transformation_a_3D(dq, GP_Rs1)

        # Matrix assembly
        matrices.G[np.ix_(ind_q1, ind_q1)]    -= jac_transformation_f_3D(lamb, zer3.copy(), GP_Rs1)
        matrices.H[np.ix_(ind_c, ind_q1[3:])] = - khi_1(d2p, GP_Rs1)
        matrices.I[np.ix_(ind_c, ind_q1)]     = \
            self.bmgt_2xiw0 * TF_v_q - self.bmgt_w02 * C
        matrices.I[np.ix_(ind_c, ind_dq1)]    = TF_a_q - self.bmgt_2xiw0 * C
        return matrices

    def Static(self, y, matrices):
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S
        # with B the fixed point in the galilean frame
        ind_q1  = self.ind_q1[:7]
        ind_c  = self.ind_c

        q  = y[ind_q1]
        Lamb = y[ind_c + matrices.N]

        GP_Rs1 = self.GP_Rs1

        # Acceleration terms
        Ca = - transformation_v_3D(q, GP_Rs1)
        # Position and Velocity term d_AB
        AB   = self.OP_R0 - position(q, GP_Rs1)

        # Matrix assembly
        matrices.A[np.ix_(ind_q1, ind_q1)] -= jac_transformation_f_3D(Lamb, zer3.copy(), GP_Rs1)
        matrices.C[np.ix_(ind_c, ind_q1)]  = Ca
        matrices.B[ind_q1] += Ca.T @ Lamb
        matrices.D[ind_c] = AB
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = Spherical_1sFix()
        i._copy(self)
        i.ind_c      = self.ind_c
        i.OP_R0      = self.OP_R0
        i.bmgt_2xiw0 = self.bmgt_2xiw0
        i.bmgt_w02   = self.bmgt_w02

        i.GP_Rs1  = self.GP_Rs1
        
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)
        s += ".OP_R0 \t = {}\n".format(self.OP_R0)
        
        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)
        
        s += ".bmgt_2xiw0 \t = {}\n".format(self.bmgt_2xiw0)
        s += ".bmgt_w02  = {}\n".format(self.bmgt_w02)
        return s





class Spherical_2s(Interaction):
    def __init__(self, tag_S=["tag_S1", "tag_S2"],
                 tag_F=["tag_F1", "tag_F2"], OP_R0=zer3.copy()):
        super().__init__()
        # Number of contraints equations
        self.n_c = 3
        self.ind_c = []
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Parameters set by the ._build() method
        self.GP_Rs1  = []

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
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S[1]
        # with B the point defined by tag_F in Solid tag_S[2]
        ind_q1 = self.ind_q1[:7]
        ind_q2 = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        ind_c  = self.ind_c

        q1  = y[ind_q1]
        dq1 = y[ind_dq1]
        q2  = y[ind_q2]
        dq2 = y[ind_dq2]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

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
        matrices.C[np.ix_(ind_c, ind_q1)] = Ca
        matrices.C[np.ix_(ind_c, ind_q2)] = Cb
        matrices.D[ind_c] = Da + Db \
            + self.bmgt_2xiw0 * (d_AB2 - d_AB1) + self.bmgt_w02 * (AB2 - AB1)
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, matrices):
        """
        Jacobian of constrains terms.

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
        ind_c   = self.ind_c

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
        Ca      = - transformation_v_3D(q1, GP_Rs1)
        TF_v_q1 =   transformation_v_3D(dq1, GP_Rs1)
        TF_v_q1[:,:3] = 0
        TF_a_q1 =   transformation_a_3D(dq1, GP_Rs1) + jac_transformation_a_3D(dq1, GP_Rs1)

        Cb      =   transformation_v_3D(q2, GP_Rs2)
        TF_v_q2 = - transformation_v_3D(dq2, GP_Rs2)
        TF_v_q2[:,:3] = 0
        TF_a_q2 = - transformation_a_3D(dq2, GP_Rs2) - jac_transformation_a_3D(dq2, GP_Rs2)

        # Matrix assembly
        matrices.G[np.ix_(ind_q1, ind_q1)]   += - jac_transformation_f_3D(lamb, zer3.copy(), GP_Rs1)
        matrices.G[np.ix_(ind_q2, ind_q2)]   +=   jac_transformation_f_3D(lamb, zer3.copy(), GP_Rs2)
        matrices.H[np.ix_(ind_c, ind_q1[3:])] = - khi_1(d2q1, GP_Rs1)
        matrices.H[np.ix_(ind_c, ind_q2[3:])] =   khi_1(d2q2, GP_Rs2)
        matrices.I[np.ix_(ind_c, ind_q1)]     = self.bmgt_2xiw0 * TF_v_q1 - self.bmgt_w02 * Ca
        matrices.I[np.ix_(ind_c, ind_q2)]     = self.bmgt_2xiw0 * TF_v_q2 - self.bmgt_w02 * Cb
        matrices.I[np.ix_(ind_c, ind_dq1)]    = TF_a_q1 - self.bmgt_2xiw0 * Ca
        matrices.I[np.ix_(ind_c, ind_dq2)]    = TF_a_q2 - self.bmgt_2xiw0 * Cb
        return matrices

    def Static(self, y, matrices):
        # Vector AB = 0
        # with A the point defined by tag_F in Solid tag_S[1]
        # with B the point defined by tag_F in Solid tag_S[2]
        ind_q1 = self.ind_q1[:7]
        ind_q2 = self.ind_q2[:7]
        ind_c  = self.ind_c

        q1  = y[ind_q1]
        q2  = y[ind_q2]
        Lamb = y[ind_c + matrices.N]

        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2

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
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = Spherical_2s()
        i._copy(self)
        i.ind_c      = self.ind_c
        i.bmgt_2xiw0 = self.bmgt_2xiw0
        i.bmgt_w02   = self.bmgt_w02

        i.GP_Rs1  = self.GP_Rs1

        i.ind_q2  = self.ind_q2
        i.ind_dq2 = self.ind_dq2
        i.GP_Rs2  = self.GP_Rs2
        return i

    def __repr__(self):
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
        return s


