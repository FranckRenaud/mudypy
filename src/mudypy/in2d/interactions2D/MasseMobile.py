# -*- coding: utf-8 -*-
"""
MasseMobile : masse ponctuelle qui roule sur une suite de solides selon une loi x(t) imposée.

Le point de contact P a pour abscisse x(t) et pour hauteur z_contact (R0, configuration
initiale). Sur le solide qui le porte, GP(t) = R(θ0)ᵀ·([x(t), z_contact] − G0) se déplace
dans le repère solide, d'où l'accélération absolue :
    a_P = Tv·d2q + θ̇²·Ra·GP + 2θ̇·Rv·dGP + R·d2GP
Contribution au modèle :
    A += m·Tvᵀ·Tv
    B += Tvᵀ·m·(g − θ̇²·Ra·GP − 2θ̇·Rv·dGP − R·d2GP)
Avec inertie=False, seul le poids est appliqué (force mobile).
"""

import numpy as np

from ...interaction import Interaction
from ..utils2D import rotation, rotation_v, rotation_a, transformation_v, I_theta_theta


class MasseMobile(Interaction):
    """
    tag_S        : solides parcourus, dans l'ordre
    limites      : abscisses [m, R0] des bords des solides (len(tag_S) + 1 valeurs croissantes)
    z_contact    : hauteur [m, R0] du point de contact (ex. dessus du tablier)
    t_loi, x_loi : loi tabulée de l'abscisse de la masse, interpolée linéairement ;
                   vitesse et accélération par différences finies
    masse        : [kg]
    inertie      : False -> poids seul
    actif        : False pour désactiver la masse (ex. calcul du repos à vide)
    """

    def __init__(self, tag_S=(), limites=(), z_contact=0., t_loi=(0., 1.), x_loi=(0., 0.),
                 masse=0., inertie=True):
        super().__init__()
        self.n_c = 0
        self.tag_S = list(tag_S)
        self.limites = np.asarray(limites, float)
        self.z_contact = float(z_contact)
        self.t_loi = np.asarray(t_loi, float)
        self.x_loi = np.asarray(x_loi, float)
        self.v_loi = np.gradient(self.x_loi, self.t_loi)
        self.a_loi = np.gradient(self.v_loi, self.t_loi)
        self.masse = float(masse)
        self.inertie = inertie
        self.actif = True
        self.ind_c = []
        self.g = 9.81
        self._solides = []

    def _build(self, solids, param, info):
        self.g = param.g
        self._solides = [(solids[t].ind_q, solids[t].ind_dq, solids[t].q_t0.copy()) for t in self.tag_S]

    def position(self, t):
        return float(np.interp(t, self.t_loi, self.x_loi))

    def _etat(self, t, y):
        """Solide porteur et grandeurs utiles au point de contact (None si pas d'effet)."""
        x = self.position(t)
        if not self.actif or self.masse == 0. or not self.limites[0] <= x <= self.limites[-1]:
            return None
        i = min(int(np.searchsorted(self.limites, x, side='right')) - 1, len(self.tag_S) - 1)
        ind_q, ind_dq, q0 = self._solides[i]
        R0t = rotation(q0).T
        GP = R0t @ (np.array([x, self.z_contact]) - q0[:2])
        dGP = R0t @ np.array([np.interp(t, self.t_loi, self.v_loi), 0.])
        d2GP = R0t @ np.array([np.interp(t, self.t_loi, self.a_loi), 0.])
        q = y[ind_q]
        w = y[ind_dq][2]
        # Effort sur le pont hors terme Tv·d2q (porté par A)
        F = self.masse * np.array([0., -self.g])
        if self.inertie:
            F = F - self.masse * (w**2 * rotation_a(q) @ GP + 2 * w * rotation_v(q) @ dGP
                                  + rotation(q) @ d2GP)
        return ind_q, q, w, GP, dGP, d2GP, F

    def fun(self, t, y, matrices):
        e = self._etat(t, y)
        if e is None:
            return matrices
        ind_q, q, w, GP, dGP, d2GP, F = e
        Tv = transformation_v(q, GP)
        matrices.B[ind_q] += Tv.T @ F
        if self.inertie:
            matrices.A[np.ix_(ind_q, ind_q)] += self.masse * Tv.T @ Tv
        return matrices

    def jac(self, t, y, matrices):
        e = self._etat(t, y)
        if e is None:
            return matrices
        ind_q, q, w, GP, dGP, d2GP, F = e
        Tv = transformation_v(q, GP)
        col = np.ix_(ind_q, [ind_q[2]])
        # dB/dθ : bras de levier (Ra·GP) et rotation des termes d'inertie
        matrices.K_soft[np.ix_(ind_q, ind_q)] += I_theta_theta * float(F @ rotation_a(q) @ GP)
        if self.inertie:
            dF = -self.masse * (-w**2 * rotation_v(q) @ GP + 2 * w * rotation_a(q) @ dGP
                                + rotation_v(q) @ d2GP)
            matrices.K_soft[col] += (Tv.T @ dF)[:, None]
            # −d(A·d2q)/dθ, A dépendant de θ par Tv
            d2q = matrices.d2q_k[ind_q]
            u_t = rotation_a(q) @ GP
            matrices.K_soft[col] -= self.masse * np.r_[u_t * d2q[2], u_t @ d2q[:2]][:, None]
            # dB/dθ̇
            dF_w = -self.masse * (2 * w * rotation_a(q) @ GP + 2 * rotation_v(q) @ dGP)
            matrices.E_soft[col] += (Tv.T @ dF_w)[:, None]
        return matrices

    def fun_post(self, t, y, res):
        res.x_masse = np.array([self.position(ti) for ti in np.atleast_1d(t)])

    def draw(self):
        pass

    def copy(self):
        i = MasseMobile(tag_S=self.tag_S, limites=self.limites, z_contact=self.z_contact,
                        t_loi=self.t_loi, x_loi=self.x_loi, masse=self.masse, inertie=self.inertie)
        i._copy(self)
        i.actif = self.actif
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".masse \t = {} kg\n".format(self.masse)
        s += ".inertie = {}\n".format(self.inertie)
        s += ".limites = {}\n".format(self.limites)
        s += ".z_contact = {}\n".format(self.z_contact)
        s += ".loi \t = {} points, t = [{}, {}] s\n".format(len(self.t_loi), self.t_loi[0], self.t_loi[-1])
        s += ".actif \t = {}\n".format(self.actif)
        return s

