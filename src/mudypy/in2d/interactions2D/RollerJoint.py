"""
RollerJoint_1sFix : appui sur rouleau (pivot-glissant).

Contrainte : deplacement vertical Z = 0 (1 equation de contrainte).
Libre      : deplacement horizontal X (translation debloquee).

Derive de HingeJoint_1sFix dont on ne garde que la ligne Z
de la matrice de transformation.

Jacobienne exacte
-----------------
  g_z = OP_R0[1] - position(q, GP)[1] = 0

  C   = -Tv[1:2, :]         (1x3)
  D   = (Ta@dq)[1] + 2xiw0*Tv[1,:]@dq - w02*g_z

Quatre contributions a jac() :
  jac_q  -= I_thth * (-lam * (Ra@GP)[1])
  C_q     = outer(-d2q[theta]*(Ra@GP)[1], e3)    (1x3)
  D_q     = w02*Tv[1:2,:] + col_theta            (1x3)
  D_dq    = [0,1,2*dq[theta]*RaGP[1]] + b2xw*Tv[1:2,:]  (1x3)
"""

import numpy as np

from ...interaction import Interaction
from ..utils2D import zer2, position, velocity, transformation_v, \
    transformation_a, rotation_v, rotation_a, Id2, I_theta_theta

_e3 = np.array([0., 0., 1.])


class RollerJoint_1sFix(Interaction):
    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=zer2):
        super().__init__()
        self.n_c = 1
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

        Tv = transformation_v(q, self.GP_Rs)       # (2, 3)
        Ta = transformation_a(q, dq, self.GP_Rs)   # (2, 3)

        Ca = -Tv[1:2, :]                                   # (1, 3)
        Da = (Ta @ dq)[1:2]                                # (1,)
        d_AB_z = -velocity(q, dq, self.GP_Rs)[1:2]            # (1,)
        AB_z = (self.OP_R0 - position(q, self.GP_Rs))[1:2]  # (1,)

        matrices.C[np.ix_(self.ind_c, self.ind_q)] = Ca
        matrices.D[self.ind_c] = (Da
                                  - self.bmgt_2xiw0 * d_AB_z
                                  - self.bmgt_w02 * AB_z)
        return matrices

    def jac(self, t, y, matrices):
        """
        Remplit dans matrices :
          jac_q  +=  ∂(Cᵀ·λ)/∂q      (colonne θ uniquement)
          C_q     =  ∂(C·d2q)/∂q      (1×3)
          D_q     =  ∂D/∂q            (1×3)
          D_dq    =  ∂D/∂dq           (1×3)

        Necessite matrices.lambda_c et matrices.d2q_k.
        """
        q = y[self.ind_q]
        dq = y[self.ind_dq]
        GP = self.GP_Rs

        lam = matrices.lambda_c[self.ind_c]   # (1,)
        d2q = matrices.d2q_k[self.ind_q]       # (3,)

        Tv = transformation_v(q, GP)          # (2×3)
        Rv = rotation_v(q)                    # (2×2)
        Ra = rotation_a(q)                    # (2×2)
        RvGP = Rv @ GP                          # (2,)
        RaGP = Ra @ GP                          # (2,)

        # ── 1. ∂(Cᵀ·λ)/∂q ────────────────────────────────────────────────
        # C = −Tv[1:2,:]  =>  (Cᵀ·λ)[θ] = −λ·(Rv·GP)[1]
        # ∂/∂θ = −λ·(Ra·GP)[1]
        jac_c = I_theta_theta * (-lam[0] * RaGP[1])
        matrices.Jc[np.ix_(self.ind_q, self.ind_q)] += jac_c

        # ── 2. C_q = ∂(C·d2q)/∂q  (1×3) ──────────────────────────────────
        # Seule la colonne θ est non nulle : −d2q[θ]·(Ra·GP)[1]
        C_q = np.zeros((1, 3))
        C_q[0, 2] = -d2q[2] * RaGP[1]
        matrices.C_q[np.ix_(self.ind_c, self.ind_q)] = C_q

        # ── 3. D_q = ∂D/∂q  (1×3) ────────────────────────────────────────
        # ∂D/∂(x,z) = ω₀²·Tv[1,0:2]
        # ∂D/∂θ     = −dq[θ]²·(Rv·GP)[1] + 2ξω₀·dq[θ]·(Ra·GP)[1]
        #             + ω₀²·(Rv·GP)[1]
        D_q = self.bmgt_w02 * Tv[1:2, :].copy()
        # D_dq[0, 1] = 1.0  erreur precedente
        D_q[0, 2] += (-dq[2]**2 * RvGP[1]
                      + self.bmgt_2xiw0 * dq[2] * RaGP[1])
        matrices.D_q[np.ix_(self.ind_c, self.ind_q)] = D_q

        # ── 4. D_dq = ∂D/∂dq  (1×3) ──────────────────────────────────────
        # ∂(Ta·dq)[1]/∂dq = [0, 1, 2·dq[θ]·(Ra·GP)[1]]
        # + 2ξω₀·Tv[1,:]
        D_dq = np.zeros((1, 3))
        D_dq[0, 2] = 2.0 * dq[2] * RaGP[1]
        D_dq += self.bmgt_2xiw0 * Tv[1:2, :]
        matrices.D_dq[np.ix_(self.ind_c, self.ind_q)] = D_dq

        return matrices

    def fun_post(self):
        pass

    def draw(self):
        pass

    def copy(self):
        i = RollerJoint_1sFix()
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
