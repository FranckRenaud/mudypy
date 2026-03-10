"""
RollerJoint_1sFix : appui sur rouleau (pivot-glissant).

Contrainte : déplacement vertical Z = 0 (1 équation de contrainte).
Libre      : déplacement horizontal X (translation débloquée).

Dérivé de HingeJoint_1sFix dont on ne garde que la ligne Z
de la matrice de transformation.
"""

import numpy as np
from ...interaction import Interaction
from ..utils2D import zer2, position, velocity, transformation_v, \
    transformation_a, virtual_power


class RollerJoint_1sFix(Interaction):
    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=zer2):
        super().__init__()
        # 1 seule équation de contrainte (z uniquement)
        self.n_c = 1
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Position de l'appui dans le repère galiléen
        self.OP_R0 = OP_R0
        # Paramètres renseignés par _build()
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

        # On ne prend que la ligne Z (indice 1) de la matrice 2×3
        Tv = transformation_v(q, self.GP_Rs)   # (2, 3)
        Ta = transformation_a(q, dq, self.GP_Rs)  # (2, 3)

        Ca = - Tv[1:2, :]          # (1, 3) – contrainte z seulement
        Da = (Ta @ dq)[1:2]        # (1,)

        # Stabilisation de Baumgarte sur z uniquement
        d_AB_z = - velocity(q, dq, self.GP_Rs)[1:2]   # (1,)
        AB_z = (self.OP_R0 - position(q, self.GP_Rs))[1:2]  # (1,)

        # Assemblage
        matrices.C[np.ix_(self.ind_c, self.ind_q)] = Ca
        matrices.D[self.ind_c] = Da \
            - self.bmgt_2xiw0 * d_AB_z \
            - self.bmgt_w02 * AB_z

        return matrices

    def fun_post(self):
        pass

    def jac(self):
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
        s += ".ind_c \t = {}\n".format(self.ind_c)
        s += ".OP_R0 \t = {}\n".format(self.OP_R0)
        s += ".GP_Rs  = {}\n".format(self.GP_Rs)
        s += ".bmgt_2xiw0 \t = {}\n".format(self.bmgt_2xiw0)
        s += ".bmgt_w02   = {}\n".format(self.bmgt_w02)
        return s
