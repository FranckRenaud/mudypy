# -*- coding: utf-8 -*-
"""
Created on Tue Jan 30 10:04:05 2024

@author: renaudf
"""

import numpy as np

from ...interaction import Interaction
from ..utils2D import zer2, position, rotation, rotation_v, rotation_a, \
    velocity, transformation_v, transformation_a, virtual_power, \
    I_theta_theta, deflection, load_direction


# =============================================================================
# Fonctions standalone
# =============================================================================

def rotation_S_L(theta_i_L):
    """
    Matrice de passage du repere du solide i vers le repere de liaison Li.
    R_{Li←Si}
    """
    c, s = np.cos(theta_i_L), np.sin(theta_i_L)
    return np.array([[c, -s], [s, c]]).T


def angles(q_i, theta_i_L, q_j, theta_j_L):
    """Angle relatif du repere de liaison j par rapport au repere de liaison i."""
    return theta_j_L + q_j[2] - theta_i_L - q_i[2]


def bushing_rotation(q_i, dq_i, theta_i_L, q_j, dq_j, theta_j_L, k_ang, c_ang):
    """Moment du bushing exerce par j sur i."""
    theta_JonI = angles(q_i, theta_i_L, q_j, theta_j_L)
    return k_ang * theta_JonI + c_ang * (dq_j[2] - dq_i[2])


def bushing_translation(q_i, dq_i, theta_i_L, GP_i,
                        q_j, dq_j, theta_j_L, GP_j,
                        k_x, k_z, c_x, c_z):
    """Force du bushing exercee par j sur i, exprimee dans R0."""
    AB, d_AB = deflection(q_i, dq_i, GP_i, q_j, dq_j, GP_j)

    # R_{Li←Si} : rotation du repere du solide i vers le repere de liaison Li
    R_LiSi = rotation_S_L(theta_i_L)

    # R_{Li←0} = R_{Li←Si} @ R_{0←Si}^t  :  rotation de R0 vers Li
    R_Li0 = R_LiSi @ rotation(q_i).T
    # dR_{Li←0}/dt = R_{Li←Si} @ dR_{0←Si}^t/dt
    dR_Li0_dt = dq_i[2] * (R_LiSi @ rotation_v(q_i).T)

    AB_Li = R_Li0 @ AB
    dAB_Li = dR_Li0_dt @ AB + R_Li0 @ d_AB

    F_Li = np.array([k_x * AB_Li[0] + c_x * dAB_Li[0],
                     k_z * AB_Li[1] + c_z * dAB_Li[1]])

    # Retour dans R0 : F_i = R_{Li←0}^t @ F_Li = R_{0←Li} @ F_Li
    return R_Li0.T @ F_Li


def stiffness_damping_bushing_2s(q_i, dq_i, GP_i, theta_i_L,
                                 q_j, dq_j, GP_j, theta_j_L,
                                 k_x, k_z, c_x, c_z, k_ang, c_ang):
    """
    Jacobiennes analytiques K (6x6) et E (6x6) du vecteur
    B = [Bi(3), Bj(3)] par rapport a q = [qi, qj] et dq = [dqi, dqj].

    Basees sur les equations (25) et (26) du cours (section 11.3).
    Validees par differences finies (erreur relative < 1e-6).

    Notations conformes au cours DYMU_2D :
      - i = solide i (Sa), j = solide j (Sb)
      - R_{0←Si} = rotation(q_i)            (eq. 1)
      - Tv_i = Tv(i, Pi), Ta_i = Ta(i, Pi)  (eq. 6 et 9)
      - Tv_j = Tv(j, Pj), Ta_j = Ta(j, Pj)
      - F_i  : effort de j sur i exprime dans R0
      - I_theta_theta : matrice diag(0, 0, 1)
      - K_ii, K_ij, K_ji, K_jj : blocs de K  (eq. 25)
      - E_ii, E_ij, E_ji, E_jj : blocs de E  (eq. 26)
    """
    AB, d_AB = deflection(q_i, dq_i, GP_i, q_j, dq_j, GP_j)

    # R_{Li←Si} : rotation du repere du solide i vers le repere de liaison Li
    R_LiSi = rotation_S_L(theta_i_L)

    # R_{Li←0} = R_{Li←Si} @ R_{0←Si}^t
    R_Li0 = R_LiSi @ rotation(q_i).T
    # dR_{Li←0}/dtheta_i = R_{Li←Si} @ Rv(theta_i)^t
    dR_Li0_dtheta_i = R_LiSi @ rotation_v(q_i).T
    # dR_{Li←0}/dt
    dR_Li0_dt = dq_i[2] * dR_Li0_dtheta_i

    # Matrices de raideur et d'amortissement dans le repere de liaison Li
    K_Li = np.diag([k_x, k_z])
    C_Li = np.diag([c_x, c_z])

    # Effort F_i exprime dans R0
    F_Li = K_Li @ (R_Li0 @ AB) + C_Li @ (dR_Li0_dt @ AB + R_Li0 @ d_AB)
    F_i = R_Li0.T @ F_Li

    # Matrices de raideur et d'amortissement effectives dans R0
    # K_R0 = R_{0←Li} @ K_Li @ R_{Li←0}
    K_R0 = R_Li0.T @ K_Li @ R_Li0
    C_R0 = R_Li0.T @ C_Li @ R_Li0

    # Matrices de transformation cinematique  (eq. 6 et 9)
    Tv_i = transformation_v(q_i, GP_i)
    Ta_i = transformation_a(q_i, dq_i, GP_i)
    Tv_j = transformation_v(q_j, GP_j)
    Ta_j = transformation_a(q_j, dq_j, GP_j)

    # Colonne theta_i de dF_i/dq_i
    dFi_dtheta_i = (dR_Li0_dtheta_i.T @ F_Li
                    + R_Li0.T @ K_Li @ dR_Li0_dtheta_i @ AB
                    + R_Li0.T @ C_Li @ dR_Li0_dtheta_i @ d_AB
                    + R_Li0.T @ C_Li @ (dq_i[2] * R_LiSi @ rotation_a(q_i).T) @ AB)

    # Colonne theta_i de dF_i/d(dq_i)
    dFi_dtheta_i_ddqi = R_Li0.T @ C_Li @ dR_Li0_dtheta_i @ AB

    # dF_i/dq_i,  dF_i/dq_j,  dF_i/d(dq_i),  dF_i/d(dq_j)
    dFi_dqi = -(K_R0 + R_Li0.T @ C_Li @ dR_Li0_dt) @ Tv_i - np.outer(C_R0 @ Ta_i[:, 2], np.array([0., 0., 1.])) \
        + np.outer(dFi_dtheta_i,      np.array([0., 0., 1.]))
    dFi_dqj = (K_R0 + R_Li0.T @ C_Li @ dR_Li0_dt) @ Tv_j + \
        np.outer(C_R0 @ Ta_j[:, 2], np.array([0., 0., 1.]))
    dFi_ddqi = -C_R0 @ Tv_i \
        + np.outer(dFi_dtheta_i_ddqi, np.array([0., 0., 1.]))
    dFi_ddqj = C_R0 @ Tv_j

    # Terme geometrique I_theta_theta * (F_i^t @ Ra(theta_i) @ GiPi^{Ri})
    geom_i = I_theta_theta * float(F_i @ rotation_a(q_i) @ GP_i)
    geom_j = -I_theta_theta * float(F_i @ rotation_a(q_j) @ GP_j)  # F_j = -F_i

    # Blocs 3x3 de K et E  (eq. 25 et 26)
    K_ii = Tv_i.T @ dFi_dqi + geom_i
    K_ij = Tv_i.T @ dFi_dqj
    K_ji = Tv_j.T @ (-dFi_dqi)
    K_jj = Tv_j.T @ (-dFi_dqj) + geom_j
    E_ii = Tv_i.T @ dFi_ddqi
    E_ij = Tv_i.T @ dFi_ddqj
    E_ji = Tv_j.T @ (-dFi_ddqi)
    E_jj = Tv_j.T @ (-dFi_ddqj)

    # Contribution angulaire du bushing
    # dM_i/dqi = -k_ang,  dM_i/dqj = +k_ang  =>  via [0,0,1]^t [0,0,1]  (eq. 25)
    # dM_i/d(dqi) = -c_ang,  dM_i/d(dqj) = +c_ang                       (eq. 26)
    K_ii -= k_ang * I_theta_theta
    K_ij += k_ang * I_theta_theta
    K_ji += k_ang * I_theta_theta
    K_jj -= k_ang * I_theta_theta

    E_ii -= c_ang * I_theta_theta
    E_ij += c_ang * I_theta_theta
    E_ji += c_ang * I_theta_theta
    E_jj -= c_ang * I_theta_theta

    K = np.block([[K_ii, K_ij], [K_ji, K_jj]])
    E = np.block([[E_ii, E_ij], [E_ji, E_jj]])
    return K, E


# =============================================================================
# Bushing_1sFix
# =============================================================================

def stiffness_damping_bushing_1sFix(q_i, dq_i, GP_i, OP_R0, k, c):
    """
    Jacobiennes analytiques K (3x3) et E (3x3) pour un bushing isotrope
    entre le point Pi du solide i et un point fixe du repere galileen.

    F_i = k * AB  +  c * d_AB   (isotrope, pas de repere local)

    d'ou :
        dF_i/dq_i  = -k * Tv_i  -  c * Ta_i          (eq. 23-24)
        dF_i/ddq_i = -c * Tv_i                        (eq. 24)

    Blocs K et E (eq. 25 et 26) :
        K_ii = Tv_i^t @ dF_i/dq_i  + I_theta_theta * (F_i^t @ Ra(theta_i) @ GP_i)
        E_ii = Tv_i^t @ dF_i/ddq_i
    """
    AB = OP_R0 - position(q_i, GP_i)
    d_AB = -velocity(q_i, dq_i, GP_i)
    F_i = k * AB + c * d_AB

    # Matrices de transformation cinematique
    Tv_i = transformation_v(q_i, GP_i)
    Ta_i = transformation_a(q_i, dq_i, GP_i)

    # dF_i/dq_i  et  dF_i/d(dq_i)
    dFi_dqi = dFi_dqi = -k * Tv_i - \
        np.outer(c * Ta_i[:, 2], np.array([0., 0., 1.]))
    dFi_ddqi = -c * Tv_i

    # Terme geometrique I_theta_theta * (F_i^t @ Ra(theta_i) @ GP_i)
    geom_i = I_theta_theta * float(F_i @ rotation_a(q_i) @ GP_i)

    # Blocs K_ii et E_ii
    K_ii = Tv_i.T @ dFi_dqi + geom_i
    E_ii = Tv_i.T @ dFi_ddqi
    return K_ii, E_ii


class Bushing_1sFix(Interaction):
    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=zer2, k=1e4, c=1e2):
        super().__init__()
        self.n_c = 0
        self.tag_S = tag_S
        self.tag_F = tag_F
        self.OP_R0 = OP_R0
        self.k = k
        self.c = c
        self.ind_c = []
        self.GP_Rs = []

    def _build(self, solids, param, info):
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.ind_q = s.ind_q
        self.ind_dq = s.ind_dq
        self.GP_Rs = f.position

    def fun(self, t, y, matrices):
        q = y[self.ind_q]
        dq = y[self.ind_dq]
        AB = self.OP_R0 - position(q, self.GP_Rs)
        d_AB = -velocity(q, dq, self.GP_Rs)
        F = self.k * AB + self.c * d_AB
        matrices.B[np.ix_(self.ind_q)] += virtual_power(
            Fext=F, Mext=0, q=q, GP_Rs=self.GP_Rs)
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, matrices):
        q = y[self.ind_q]
        dq = y[self.ind_dq]
        K_ii, E_ii = stiffness_damping_bushing_1sFix(
            q, dq, self.GP_Rs, self.OP_R0, self.k, self.c)
        matrices.K_soft[np.ix_(self.ind_q, self.ind_q)] += K_ii
        matrices.E_soft[np.ix_(self.ind_q, self.ind_q)] += E_ii
        return matrices

    def draw(self):
        pass

    def copy(self):
        i = Bushing_1sFix()
        i._copy(self)
        i.tag_S = self.tag_S
        i.tag_F = self.tag_F
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".ind_c \t = {}\n".format(self.ind_c)
        s += ".OP_R0 \t = {}\n".format(self.OP_R0)
        s += ".GP_Rs  = {}\n".format(self.GP_Rs)
        return s


# =============================================================================
# Bushing_2s
# =============================================================================

class Bushing_2s(Interaction):
    def __init__(self, label="Bushing_2s",
                 tag_S=["tag_Si", "tag_Sj"],
                 tag_F=["tag_Fi", "tag_Fj"],
                 k_x=1e3, k_z=1e3, c_x=1., c_z=1.,
                 k_ang=0., c_ang=0.):
        super().__init__()
        self.label = label
        self.n_c = 0
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Loi de comportement
        self.k_x = k_x
        self.k_z = k_z
        self.c_x = c_x
        self.c_z = c_z
        self.k_ang = k_ang
        self.c_ang = c_ang
        # Remplis par _build()  —  i = solide i, j = solide j
        self.ind_q_i = []
        self.ind_dq_i = []
        self.GP_i = []
        self.theta_i_L = 0.
        self.ind_q_j = []
        self.ind_dq_j = []
        self.GP_j = []
        self.theta_j_L = 0.

    def _build(self, solids, param, info):
        s_i = solids[self.tag_S[0]]
        f_i = s_i.frames[self.tag_F[0]]
        self.ind_q_i = s_i.ind_q
        self.ind_dq_i = s_i.ind_dq
        self.GP_i = f_i.position
        self.theta_i_L = f_i.theta
        s_j = solids[self.tag_S[1]]
        f_j = s_j.frames[self.tag_F[1]]
        self.ind_q_j = s_j.ind_q
        self.ind_dq_j = s_j.ind_dq
        self.GP_j = f_j.position
        self.theta_j_L = f_j.theta

    def fun(self, t, y, matrices):
        q_i = y[self.ind_q_i]
        dq_i = y[self.ind_dq_i]
        q_j = y[self.ind_q_j]
        dq_j = y[self.ind_dq_j]

        # F_i : effort de j sur i  /  M_i : moment de j sur i
        F_i = bushing_translation(q_i, dq_i, self.theta_i_L, self.GP_i,
                                  q_j, dq_j, self.theta_j_L, self.GP_j,
                                  self.k_x, self.k_z, self.c_x, self.c_z)
        M_i = bushing_rotation(q_i, dq_i, self.theta_i_L,
                               q_j, dq_j, self.theta_j_L,
                               self.k_ang, self.c_ang)

        matrices.B[np.ix_(self.ind_q_i)] += virtual_power(
            Fext=F_i, Mext=M_i, q=q_i, GP_Rs=self.GP_i)
        matrices.B[np.ix_(self.ind_q_j)] += virtual_power(
            Fext=-F_i, Mext=-M_i, q=q_j, GP_Rs=self.GP_j)
        return matrices

    def jac(self, t, y, matrices):
        q_i = y[self.ind_q_i]
        dq_i = y[self.ind_dq_i]
        q_j = y[self.ind_q_j]
        dq_j = y[self.ind_dq_j]

        K, E = stiffness_damping_bushing_2s(
            q_i, dq_i, self.GP_i, self.theta_i_L,
            q_j, dq_j, self.GP_j, self.theta_j_L,
            self.k_x, self.k_z, self.c_x, self.c_z,
            self.k_ang, self.c_ang)

        ind = np.concatenate([self.ind_q_i, self.ind_q_j])
        matrices.K_soft[np.ix_(ind, ind)] += K
        matrices.E_soft[np.ix_(ind, ind)] += E
        return matrices

    def fun_post(self, t, y, res):
        Nt = len(t)
        res.F_JonI = np.zeros((2, Nt))
        res.M_JonI = np.zeros(Nt)
        for ind in range(Nt):
            q_i = y[self.ind_q_i,  ind]
            dq_i = y[self.ind_dq_i, ind]
            q_j = y[self.ind_q_j,  ind]
            dq_j = y[self.ind_dq_j, ind]
            res.F_JonI[:, ind] = bushing_translation(
                q_i, dq_i, self.theta_i_L, self.GP_i,
                q_j, dq_j, self.theta_j_L, self.GP_j,
                self.k_x, self.k_z, self.c_x, self.c_z)
            res.M_JonI[ind] = bushing_rotation(
                q_i, dq_i, self.theta_i_L,
                q_j, dq_j, self.theta_j_L,
                self.k_ang, self.c_ang)

    # ── Methodes utilitaires (diagnostics) ───────────────────────────────────

    def fun_angles(self, t, y):
        q_i = y[self.ind_q_i]
        q_j = y[self.ind_q_j]
        return (self.theta_i_L, self.theta_j_L,
                angles(q_i, self.theta_i_L, q_j, self.theta_j_L))

    def fun_couple(self, t, y):
        q_i = y[self.ind_q_i]
        dq_i = y[self.ind_dq_i]
        q_j = y[self.ind_q_j]
        dq_j = y[self.ind_dq_j]
        return bushing_rotation(q_i, dq_i, self.theta_i_L,
                                q_j, dq_j, self.theta_j_L,
                                self.k_ang, self.c_ang)

    def fun_effort(self, t, y):
        q_i = y[self.ind_q_i]
        dq_i = y[self.ind_dq_i]
        q_j = y[self.ind_q_j]
        dq_j = y[self.ind_dq_j]
        return bushing_translation(q_i, dq_i, self.theta_i_L, self.GP_i,
                                   q_j, dq_j, self.theta_j_L, self.GP_j,
                                   self.k_x, self.k_z, self.c_x, self.c_z)

    def draw(self):
        pass

    def copy(self):
        i = Bushing_2s(
            label=self.label,
            tag_S=self.tag_S,  tag_F=self.tag_F,
            k_x=self.k_x,   k_z=self.k_z,
            c_x=self.c_x,   c_z=self.c_z,
            k_ang=self.k_ang,  c_ang=self.c_ang)
        i._copy(self)
        return i

    def __repr__(self):
        s = super().__repr__()
        s += ".tag_S    = {}\n".format(self.tag_S)
        s += ".tag_F    = {}\n".format(self.tag_F)
        s += ".k_x/k_z  = {} / {}\n".format(self.k_x, self.k_z)
        s += ".c_x/c_z  = {} / {}\n".format(self.c_x, self.c_z)
        s += ".k_ang    = {}\n".format(self.k_ang)
        s += ".c_ang    = {}\n".format(self.c_ang)
        s += ".GP_i     = {}\n".format(self.GP_i)
        s += ".GP_j     = {}\n".format(self.GP_j)
        return s
