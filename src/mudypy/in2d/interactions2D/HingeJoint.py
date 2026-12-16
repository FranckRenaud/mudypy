# -*- coding: utf-8 -*-
"""
Created on Tue Jan 30 10:01:32 2024

@author: renaudf
"""
import numpy as np

from ...interaction import Interaction
from ..utils2D import zer2, position, velocity, transformation_v, \
    transformation_a, virtual_power, rotation_v, rotation_a, Id2, I_theta_theta


# ── petit vecteur utilitaire ─────────────────────────────────────────────────
_e3 = np.array([0., 0., 1.])   # sélecteur de la composante theta


# =============================================================================
class HingeJoint_1sFix(Interaction):
    """
    Liaison pivot (rotule 2D) entre un solide S et un point fixe du repère
    galiléen R0.

    Contrainte :  g = OP_R0 − position(q, GP_Rs) = 0   (dim 2)

    Matrices :
        C  = −T_v(q, GP_Rs)
        D  = T_a(q,dq,GP)·dq − Baumgarte
    """

    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=zer2):
        super().__init__()
        self.n_c = 2
        self.tag_S = tag_S
        self.tag_F = tag_F
        self.OP_R0 = OP_R0
        self.ind_c = []
        self.GP_Rs = []
        self.ind_q = np.ones(3) * np.nan
        self.ind_dq = np.ones(3) * np.nan
        self.bmgt_2xiw0 = 0
        self.bmgt_w02 = 0

    def _build(self, solids, param, info):
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.ind_q = s.ind_q
        self.ind_dq = s.ind_dq
        self.GP_Rs = f.position
        self.bmgt_2xiw0 = param.bmgt._2xiw0
        self.bmgt_w02 = param.bmgt._w02

    def fun(self, t, y, matrices):
        q = y[self.ind_q]
        dq = y[self.ind_dq]
        Ca = -transformation_v(q, self.GP_Rs)
        Da = transformation_a(q, dq, self.GP_Rs) @ dq
        d_AB = -velocity(q, dq, self.GP_Rs)
        AB = self.OP_R0 - position(q, self.GP_Rs)
        matrices.C[np.ix_(self.ind_c, self.ind_q)] = Ca
        matrices.D[self.ind_c] = Da - \
            self.bmgt_2xiw0 * d_AB - self.bmgt_w02 * AB
        return matrices

    def jac(self, t, y, matrices):
        """
        Remplit les contributions de cette liaison dans :
          matrices.jac_q   +=  ∂(Cᵀ·λ)/∂q
          matrices.C_q      =  ∂(C·d2q)/∂q
          matrices.D_q      =  ∂D/∂q
          matrices.D_dq     =  ∂D/∂dq

        Nécessite dans matrices :
          .lambda_c  (n_c,)  multiplicateurs de Lagrange courants
          .d2q_k     (n_q,)  accélérations courantes d2q_k
        """
        q = y[self.ind_q]
        dq = y[self.ind_dq]
        GP = self.GP_Rs

        lam = matrices.lambda_c[self.ind_c]   # (2,)
        d2q = matrices.d2q_k[self.ind_q]       # (3,)

        Tv = transformation_v(q, GP)   # (2×3)
        Rv = rotation_v(q)             # (2×2)
        Ra = rotation_a(q)             # (2×2)

        jac_c = I_theta_theta * (-lam @ (Ra @ GP))
        matrices.Jc[np.ix_(self.ind_q, self.ind_q)] += jac_c

        C_q = np.outer(-d2q[2] * (Ra @ GP), _e3)   # (2×3)
        matrices.C_q[np.ix_(self.ind_c, self.ind_q)] = C_q

        # (2×3) : colonnes (x,y)
        D_q = self.bmgt_w02 * Tv
        D_q[:, 2] += (-dq[2]**2 * (Rv @ GP)
                      + self.bmgt_2xiw0 * dq[2] * (Ra @ GP))
        matrices.D_q[np.ix_(self.ind_c, self.ind_q)] = D_q

        D_dq = (np.concatenate([np.zeros((2,2)), (2*dq[2]*Ra@GP)[:, np.newaxis]], axis=1)
                + self.bmgt_2xiw0 * Tv)              # (2×3)
        matrices.D_dq[np.ix_(self.ind_c, self.ind_q)] = D_dq

        return matrices

    def fun_post(self):
        pass

    def draw(self):
        pass

    def copy(self):
        i = HingeJoint_1sFix()
        i._copy(self)
        i.tag_S = self.tag_S
        i.tag_F = self.tag_F
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t\t = {}\n".format(self.ind_c)
        s += ".OP_R0 \t\t = {}\n".format(self.OP_R0)
        s += ".GP_Rs  \t = {}\n".format(self.GP_Rs)
        s += ".bmgt_2xiw0 \t = {}\n".format(self.bmgt_2xiw0)
        s += ".bmgt_w02  \t = {}\n".format(self.bmgt_w02)
        return s


# =============================================================================
class HingeJoint_2s(Interaction):
    """
    Liaison pivot (rotule 2D) entre deux solides S0 et S1.

    Contrainte :  g = position(q1, GP1) − position(q0, GP0) = 0

    Matrices :
        C0 = −T_v(q0, GP0),   C1 = +T_v(q1, GP1)
        D  = (Ta0·dq0 − Ta1·dq1) − Baumgarte

    Jacobienne exacte : voir HingeJoint_1sFix (logique analogue, deux solides).
    """

    def __init__(self, tag_S=["tag_S0", "tag_S1"], tag_F=["tag_F0", "tag_F1"]):
        super().__init__()
        self.n_c = 2
        self.tag_S = tag_S
        self.tag_F = tag_F
        self.ind_c = []
        self.GP_Rs0 = []
        self.GP_Rs1 = []
        self.ind_q0 = np.ones(3) * np.nan
        self.ind_q1 = np.ones(3) * np.nan
        self.ind_dq0 = np.ones(3) * np.nan
        self.ind_dq1 = np.ones(3) * np.nan
        self.bmgt_2xiw0 = 0
        self.bmgt_w02 = 0

    def _build(self, solids, param, info):
        s0 = solids[self.tag_S[0]]
        f0 = s0.frames[self.tag_F[0]]
        self.ind_q0 = s0.ind_q
        self.ind_dq0 = s0.ind_dq
        self.GP_Rs0 = f0.position
        s1 = solids[self.tag_S[1]]
        f1 = s1.frames[self.tag_F[1]]
        self.ind_q1 = s1.ind_q
        self.ind_dq1 = s1.ind_dq
        self.GP_Rs1 = f1.position
        self.bmgt_2xiw0 = param.bmgt._2xiw0
        self.bmgt_w02 = param.bmgt._w02

    def fun(self, t, y, matrices):
        q0 = y[self.ind_q0]
        dq0 = y[self.ind_dq0]
        q1 = y[self.ind_q1]
        dq1 = y[self.ind_dq1]
        GP0 = self.GP_Rs0
        GP1 = self.GP_Rs1

        C0 = -transformation_v(q0, GP0)
        C1 = +transformation_v(q1, GP1)
        D0 = transformation_a(q0, dq0, GP0) @ dq0
        D1 = transformation_a(q1, dq1, GP1) @ dq1
        d_AB = velocity(q1, dq1, GP1) - velocity(q0, dq0, GP0)
        AB = position(q1, GP1) - position(q0, GP0)

        matrices.C[np.ix_(self.ind_c, self.ind_q0)] = C0
        matrices.C[np.ix_(self.ind_c, self.ind_q1)] = C1
        matrices.D[self.ind_c] = (
            D0 - D1) - self.bmgt_2xiw0 * d_AB - self.bmgt_w02 * AB
        return matrices

    def jac(self, t, y, matrices):
        """
        Contributions de la liaison 2 solides dans les jacobiennes.

        Solid 0 (C0 = −Tv0) : mêmes formules que 1sFix
        Solid 1 (C1 = +Tv1) : signes opposés
        """
        q0 = y[self.ind_q0]
        dq0 = y[self.ind_dq0]
        q1 = y[self.ind_q1]
        dq1 = y[self.ind_dq1]
        GP0 = self.GP_Rs0
        GP1 = self.GP_Rs1

        lam = matrices.lambda_c[self.ind_c]     # (2,)
        d2q0 = matrices.d2q_k[self.ind_q0]       # (3,)
        d2q1 = matrices.d2q_k[self.ind_q1]       # (3,)

        Tv0 = transformation_v(q0, GP0)
        Rv0 = rotation_v(q0)
        Ra0 = rotation_a(q0)
        Tv1 = transformation_v(q1, GP1)
        Rv1 = rotation_v(q1)
        Ra1 = rotation_a(q1)

        # ── Solid 0 (C0 = −Tv0) ─────────────────────────────────────────
        # ∂(C0ᵀ·λ)/∂q0  — soustrait de jac_q (convention K_eff = β̄A − jac_q)
        jac_c0 = I_theta_theta * (-lam @ (Ra0 @ GP0))
        matrices.Jc[np.ix_(self.ind_q0, self.ind_q0)] += jac_c0

        # C_q0 : ∂(C0·d2q0)/∂q0
        C_q0 = np.outer(-d2q0[2] * (Ra0 @ GP0), _e3)
        matrices.C_q[np.ix_(self.ind_c, self.ind_q0)] = C_q0

        # D_q0 : ∂D/∂q0  (contribution du solide 0)
        # D = Ta0·dq0 + 2ξω₀·Tv0·dq0 + ω₀²·pos0  (pos0 apparaît via −AB)
        D_q0 = self.bmgt_w02 * Tv0
        D_q0[:, 2] += (-dq0[2]**2 * (Rv0 @ GP0)
                       + self.bmgt_2xiw0 * dq0[2] * (Ra0 @ GP0))
        matrices.D_q[np.ix_(self.ind_c, self.ind_q0)] = D_q0

        # D_dq0 : ∂D/∂dq0
        D_dq0 = (np.concatenate([np.zeros((2,2)), (2*dq0[2]*Ra0@GP0)[:, np.newaxis]], axis=1)
                 + self.bmgt_2xiw0 * Tv0)
        matrices.D_dq[np.ix_(self.ind_c, self.ind_q0)] = D_dq0

        # ── Solid 1 (C1 = +Tv1) ─────────────────────────────────────────
        # ∂(C1ᵀ·λ)/∂q1  (signe opposé : C1 = +Tv1)
        jac_c1 = I_theta_theta * (lam @ (Ra1 @ GP1))
        matrices.Jc[np.ix_(self.ind_q1, self.ind_q1)] += jac_c1

        # C_q1 : ∂(C1·d2q1)/∂q1
        C_q1 = np.outer(d2q1[2] * (Ra1 @ GP1), _e3)
        matrices.C_q[np.ix_(self.ind_c, self.ind_q1)] = C_q1

        # D_q1 : ∂D/∂q1  (D1 et AB1 ont des signes opposés à D0/AB0)
        D_q1 = -self.bmgt_w02 * Tv1
        D_q1[:, 2] += (dq1[2]**2 * (Rv1 @ GP1)
                       - self.bmgt_2xiw0 * dq1[2] * (Ra1 @ GP1))
        matrices.D_q[np.ix_(self.ind_c, self.ind_q1)] = D_q1

        # D_dq1 : ∂D/∂dq1  (signe opposé)
        D_dq1 = -(np.concatenate([np.zeros((2,2)), (2*dq1[2]*Ra1@GP1)[:, np.newaxis]], axis=1)
                  + self.bmgt_2xiw0 * Tv1)
        matrices.D_dq[np.ix_(self.ind_c, self.ind_q1)] = D_dq1

        return matrices

    def fun_post(self):
        pass

    def draw(self):
        pass

    def copy(self):
        i = HingeJoint_2s()
        i._copy(self)
        i.tag_S = self.tag_S
        i.tag_F = self.tag_F
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t\t = {}\n".format(self.ind_c)
        s += ".GP_Rs0 \t = {}\n".format(self.GP_Rs0)
        s += ".GP_Rs1 \t = {}\n".format(self.GP_Rs1)
        s += ".bmgt_2xiw0 \t = {}\n".format(self.bmgt_2xiw0)
        s += ".bmgt_w02  \t = {}\n".format(self.bmgt_w02)
        return s
