# -*- coding: utf-8 -*-
"""
ForceExt_1s : effort extérieur appliqué en un point d'un solide.

L'effort F(t) = [Fx, Fz] est exprimé dans R0 (direction fixe, ex. câble ou poids).
Si le point P n'est pas en G, le moment est pris en compte par la puissance virtuelle :
    B_i += Tv(q, GP)^t · F(t)

Jacobienne : seul le terme géométrique dB_theta/dtheta = F · Ra(theta) · GP est non nul.
"""

import numpy as np

from ...interaction import Interaction
from ..utils2D import zer2, rotation_a, virtual_power, I_theta_theta


def force_tabulee(t_tab, Fx_tab, Fz_tab):
    """Effort tabulé interpolé linéairement, nul hors de [t_tab[0], t_tab[-1]]."""
    t_tab = np.asarray(t_tab, float)
    Fx_tab = np.asarray(Fx_tab, float)
    Fz_tab = np.asarray(Fz_tab, float)

    def F(t):
        return np.array([np.interp(t, t_tab, Fx_tab, left=0., right=0.),
                         np.interp(t, t_tab, Fz_tab, left=0., right=0.)])
    return F


class ForceExt_1s(Interaction):
    """
    tag_S : solide chargé
    tag_F : repère du point d'application (créé avec add_frame)
    F     : [Fx, Fz] constant, ou fonction t -> [Fx, Fz]   [N, dans R0]
    actif : False pour désactiver l'effort (ex. pendant un calcul statique)
    """

    def __init__(self, tag_S="tag_S", tag_F="tag_F", F=zer2):
        super().__init__()
        self.n_c = 0
        self.tag_S = tag_S
        self.tag_F = tag_F
        self.F = F
        self.actif = True
        self.ind_c = []
        self.GP_Rs = []

    def force(self, t):
        if not self.actif:
            return np.zeros(2)
        F = self.F(t) if callable(self.F) else self.F
        return np.asarray(F, float)

    def _build(self, solids, param, info):
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.ind_q = s.ind_q
        self.ind_dq = s.ind_dq
        self.GP_Rs = f.position

    def fun(self, t, y, matrices):
        q = y[self.ind_q]
        matrices.B[np.ix_(self.ind_q)] += virtual_power(
            Fext=self.force(t), Mext=0, q=q, GP_Rs=self.GP_Rs)
        return matrices

    def jac(self, t, y, matrices):
        q = y[self.ind_q]
        geom = I_theta_theta * float(self.force(t) @ rotation_a(q) @ self.GP_Rs)
        matrices.K_soft[np.ix_(self.ind_q, self.ind_q)] += geom
        return matrices

    def fun_post(self, t, y, res):
        res.F = np.array([self.force(ti) for ti in np.atleast_1d(t)]).T

    def draw(self):
        pass

    def copy(self):
        i = ForceExt_1s(tag_S=self.tag_S, tag_F=self.tag_F, F=self.F)
        i._copy(self)
        i.actif = self.actif
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".tag_S \t = {}\n".format(self.tag_S)
        s += ".tag_F \t = {}\n".format(self.tag_F)
        s += ".GP_Rs  = {}\n".format(self.GP_Rs)
        s += ".F \t = {}\n".format("fonction de t" if callable(self.F) else self.F)
        s += ".actif \t = {}\n".format(self.actif)
        return s
