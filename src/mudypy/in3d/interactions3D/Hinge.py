# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F. Renaud and A. Débarbouillé
"""

import numpy as np
from ...interaction import Interaction
from ..utils3D import zer3, zer33, zer4, \
    E_quat_minus, quat_plus, quat_minus, \
    position, velocity, rotation, rotation_inv, psi_v_3D, psi_a_3D, \
    jac_psi_f_3D, jac_psi_a_3D, khi_0, khi_1, khi_2


class Hinge_1sFix(Interaction):
    """
    An interaction with Hinge behaviour.

    It's an interaction between a frame of a body and a fixe frame.
    The both frames are at the same location and rotations limit to 1 ddl
    If A is atached to the fixed frame and B to the frame on a solid.
    ql is the quaternion for the rotation between the frames and theta the
    rotation angle.
    The kinepatic constrains is given by :
    AB = 0
    ql = [cos(theta), sin(theta), 0, 0]

    Attributes
    ----------
    n_c        : int
        Number of constrans equations
    ind_c      : np.array n_c x 1
        Indexes of this interaction in algebric system equation of multibody.
    tag_S      : list of strings
        Tag of all solid imply in this interaction.
    tag_F      : list of strings
        Tag of all frame imply in this interaction.
        The first frame is linked to the first solid, the second frame to the
        second solid, etc.
    OP_R0      : np.array 3 x 1
        Coordinate of fixed frame in reference frame.
    qs0l0      : np.array 4 x 1
        Quaternion for the rotation of the fixed frame.
    ind_q1     : np.array 8 x 1
        Indexes position of solid imply in diferential system equation of
        multibody.
    ind_dq1    : np.array 8 x 1
        Indexes velocity of solid imply in diferential system equation of
        multibody.
    GP_Rs1     : np.array 3 x 1
        Local coordinate of frame of the solid.
    qs1l1      : np.array 4 x 1
        Quaternion for the local rotation of the frame of the body and the
        reference frame of the body.
    bmgt_2xiw0 : float
        Calculate with baumgarte coeficients xi and w0.
    bmgt_w02   : float
        Calculate with baumgarte coeficients xi and w0.
    """

    def __init__(self, tag_S="tag_S", tag_F="tag_F", OP_R0=np.zeros(3), R_R0L=np.eye(3)):
        super().__init__()
        # Number of contraints equations
        self.n_c = 5
        self.ind_c = []
        # Initialize some parameters
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Position and quaternion of center of kinematic link
        self.OP_R0 = OP_R0
        self.qs0l0 = rotation_inv(R_R0L)
        self.R_L0 = R_R0L
        # Parameters set by the ._build() method
        self.GP_Rs1 = []
        self.qs1l1 = []
        self.Z1_dans_S1 = []

        self.ind_c1_q1 = []
        self.ind_c2_p1 = []
        self.ind_q1_q1 = []

        self.bmgt_2xiw0 = 0
        self.bmgt_w02 = 0

    def _build(self, solids, param, info):
        # Solid initialization
        s = solids[self.tag_S]
        f = s.frames[self.tag_F]
        self.qs1l1 = f.p
        self.Z1_dans_S1 = rotation(self.qs1l1)[:, 2]
        self.GP_Rs1 = f.position
        # Indexes initialization
        # indices des lignes de la matrice de contraintes C
        self.ind_c = info.n_c + np.arange(0, self.n_c)
        # Indice des ddl du solide tag_S ordre 0
        self.ind_q1 = s.ind_q
        # Indice des ddl du solide tag_S en vitesse (ordre 1)
        self.ind_dq1 = s.ind_dq
        # indices de la sous-matrice de masse A, celle de tag_S
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])
        # La pivot est une combinaison de 5 équations de contraintes :
        #   * 3 équations pour la rotule
        #   * Z1 perp X2
        #   * Z1 perp Y2
        # indices de la sous-matrice de contrainte de rotule
        self.ind_c1_q1 = np.ix_(self.ind_c[:3], self.ind_q1[:7])
        # indices de la sous-matrice de contraintes de perpendicularité
        # qui mettent en jeu uniquement le quaternion de tag_S
        self.ind_c2_p1 = np.ix_(self.ind_c[3:], self.ind_q1[3:7])
        # Initialization parameters
        self.bmgt_2xiw0 = param.bmgt._2xiw0
        self.bmgt_w02 = param.bmgt._w02

    def fun(self, t, y, matrices):
        """
        Terms from Hinge_1sFix (kinematic) for ivp solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
        AB = 0
        ql = [cos(theta), sin(theta), 0, 0]

        Complete the term B,C and D of matrices to the multibody model.
        B for the dynamic term and C, D for kinematic.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.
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
        # Contrainte pivot : AB = 0 (rotule) et Z_L1 perp X_L0, Z_L1 perp Y_L0
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1 = self.ind_q1[:7]
        # Position, velocity of the Solid 1 tag_S
        q1 = y[ind_q1]
        dq1 = y[self.ind_dq1[:7]]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Translations residue :
        # Indexes of translation
        ind_c = self.ind_c[:3]
        # Elongation and derivation terms
        AB = position(q1, GP_Rs1) - self.OP_R0
        d_AB = velocity(q1, dq1, GP_Rs1)
        # Jacobian of residue term
        C1t = psi_v_3D(q1, GP_Rs1)
        # Acceleration term
        D = psi_a_3D(dq1, GP_Rs1) @ dq1
        # Stabilization term
        W = self.bmgt_2xiw0 * d_AB + self.bmgt_w02 * AB
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c1_q1] = C1t
        matrices.D[ind_c] = - D - W
        # ---------------------------------------------------------------------
        # Rotations residue (Version Franck & Toni - conforme HDR eq. B.18-B.19)
        # Indexes of rotations
        ind_c = self.ind_c[3:]

        # Quaternions et dérivées
        p1 = q1[3:]
        dp1 = dq1[3:]

        # Matrice de rotation du solide 1 dans R0
        R_0_S1 = rotation(p1)

        # Axe Z du repère local L1 exprimé dans R0
        Z1_dans_S0 = R_0_S1 @ self.Z1_dans_S1

        # Contrainte g : projection de Z1 sur X0 et Y0 du repère fixe
        # g = [X_L0, Y_L0]^T @ R_0S1 @ Z_L1^S1 (équation B.18)
        g = self.R_L0[:, :2].T @ Z1_dans_S0

        # Jacobienne χ₁(p₁, Z_L1^S1) - équation (B.19)
        qui_1 = khi_1(p1, self.Z1_dans_S1)

        # Dérivée de la contrainte : dg = [X_L0, Y_L0]^T @ chi_1 @ dp1
        dg = self.R_L0[:, :2].T @ qui_1 @ dp1

        # Terme L : L = [X_L0, Y_L0]^T @ chi_2(dp1, Z_L1^S1) @ dp1
        L1 = self.R_L0[:, :2].T @ khi_2(dp1, self.Z1_dans_S1) @ dp1

        # Jacobienne C = [X_L0, Y_L0]^T @ chi_1(p1, Z_L1^S1)
        C = self.R_L0[:, :2].T @ qui_1

        # ---------------------------------------------------------------------
        # Matrix assembly avec stabilisation de Baumgarte (section B.8 HDR)
        matrices.C[self.ind_c2_p1] = C
        matrices.D[ind_c] = - L1 - self.bmgt_2xiw0 * dg - self.bmgt_w02 * g

        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from Hinge_1sFix (kinematic) for the ivp solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
        AB = 0
        ql = [cos(theta), sin(theta), 0, 0]

        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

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
        # Jacobienne de la contrainte pivot (HDR eq. B.19)
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1 = self.ind_q1[:7]
        ind_dq1 = self.ind_dq1[:7]
        # Position, velocity and acceleration of the Solid 1 tag_S
        q1 = y[ind_q1]
        dq1 = y[ind_dq1]
        d2q1 = d2q[ind_q1]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Translations residue :
        # Lagrange multiplier of translations
        ind_c = self.ind_c[:3]
        lamb_ = lamb[ind_c]
        # Jacobian of residue
        C1t = psi_v_3D(q1, GP_Rs1)
        dg_q = jac_psi_a_3D(dq1, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1] += jac_psi_f_3D(
            lamb_, zer3.copy(), GP_Rs1)
        matrices.C_q[self.ind_c1_q1] = jac_psi_a_3D(d2q1, GP_Rs1)
        matrices.D_q[self.ind_c1_q1] = - \
            self.bmgt_2xiw0 * dg_q - self.bmgt_w02 * C1t
        matrices.D_dq[self.ind_c1_q1] = - self.bmgt_2xiw0 * C1t - 2 * dg_q
        # ---------------------------------------------------------------------
        # Rotations residue (Version Franck & Toni - conforme HDR eq. B.19)
        # Indexes of rotations
        ind_c = self.ind_c[3:]

        # Quaternions
        p1 = q1[3:]
        dp1 = dq1[3:]
        d2p1 = d2q1[3:]

        # Matrice de rotation du solide 1 dans R0
        R_0_S1 = rotation(p1)

        # Axe Z du repère local L1 exprimé dans R0
        Z1_dans_S0 = R_0_S1 @ self.Z1_dans_S1

        # Jacobienne C = [X_L0, Y_L0]^T @ chi_1(p1, Z_L1^S1)
        qui_1 = khi_1(p1, self.Z1_dans_S1)
        C = self.R_L0[:, :2].T @ qui_1

        # Jacobienne de dg par rapport à p1 : dg_q = [X_L0, Y_L0]^T @ chi_2(dp1, Z1)
        dg_q = self.R_L0[:, :2].T @ khi_2(dp1, self.Z1_dans_S1)

        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C_q[self.ind_c2_p1] = self.R_L0[:,
                                                 :2].T @ khi_2(d2p1, self.Z1_dans_S1)
        matrices.D_q[self.ind_c2_p1] = - \
            self.bmgt_2xiw0 * dg_q - self.bmgt_w02 * C
        matrices.D_dq[self.ind_c2_p1] = -self.bmgt_2xiw0 * C - 2 * dg_q
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from Hinge_1sFix (kinematic) for static solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
        AB = 0
        ql = [cos(theta), sin(theta), 0, 0]

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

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
        # Contrainte pivot : AB = 0 (rotule) et Z_L1 perp X_L0, Z_L1 perp Y_L0
        # with A the fixed point in the galilean frame 0
        # with B the point defined by tag_F in Solid 1 tag_S
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1 = self.ind_q1[:7]
        # Position of the Solid 1 tag_S
        q = y[ind_q1]
        # local position of the interaction in Solid 1 tag_S
        GP_Rs1 = self.GP_Rs1
        # ---------------------------------------------------------------------
        # Translations residue :
        # Lagrange multiplier of translations
        ind_c = self.ind_c[:3]
        lamb_ = lamb[ind_c]
        # Elongation term
        AB = position(q, GP_Rs1) - self.OP_R0
        # Jacobian of residue term
        C1t = psi_v_3D(q, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1] -= jac_psi_f_3D(
            lamb_, zer3.copy(), GP_Rs1)
        matrices.C[self.ind_c1_q1] = C1t
        matrices.B[ind_q1] -= C1t.T @ lamb_
        matrices.D[ind_c] = AB
        # ---------------------------------------------------------------------
        # Rotations residue (Version Franck & Toni - conforme HDR eq. B.18-B.19)
        # Lagrange multiplier of rotations
        ind_c = self.ind_c[3:]
        lamb_ = lamb[ind_c]

        # Quaternion
        p1 = q[3:]

        # Matrice de rotation du solide 1 dans R0
        R_0_S1 = rotation(p1)

        # Axe Z du repère local L1 exprimé dans R0
        Z1_dans_S0 = R_0_S1 @ self.Z1_dans_S1

        # Contrainte g = [X_L0, Y_L0]^T @ Z1_dans_S0
        g = self.R_L0[:, :2].T @ Z1_dans_S0

        # Jacobienne C = [X_L0, Y_L0]^T @ chi_1(p1, Z_L1^S1)
        qui_1 = khi_1(p1, self.Z1_dans_S1)
        C = self.R_L0[:, :2].T @ qui_1

        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c2_p1] = C
        matrices.B[ind_q1[3:]] -= C.T @ lamb_
        matrices.D[ind_c] = g
        return matrices

    def newmark(self, t, y, lamb, matrices):
        """
        Terms from Hinge_1sFix (kinematic) for newmark solver.

        If A is atached to the fixed frame and B to the frame on a solid.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
        AB = 0
        ql = [cos(theta), sin(theta), 0, 0]

        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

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
        return self.static(y, lamb, matrices)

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
        i = Hinge_1sFix()
        i._copy(self)
        i.ind_c = self.ind_c
        i.OP_R0 = self.OP_R0
        i.qs0l0 = self.qs0l0
        i.bmgt_2xiw0 = self.bmgt_2xiw0
        i.bmgt_w02 = self.bmgt_w02

        i.GP_Rs1 = self.GP_Rs1
        i.qs1l1 = self.qs1l1

        i.ind_c1_q1 = self.ind_c1_q1
        i.ind_c2_p1 = self.ind_c2_p1
        i.ind_q1_q1 = self.ind_q1_q1
        return i

    def constraint_AB(self, result, tag_S):
        """
        Calcule l'évolution de la contrainte de translation AB au cours du temps.

        AB = position(B) - position(A) où A est le point fixe et B le point du solide.
        Cette contrainte doit tendre vers 0 pour une liaison rotule parfaite.

        Parameters
        ----------
        result : Result object
            Résultat de la simulation contenant les positions au cours du temps.
        tag_S : str
            Tag du solide concerné par cette interaction.

        Returns
        -------
        AB : np.array (3, n_t)
            Évolution de AB au cours du temps (en m).
        """
        n_t = result.n_t
        q = result.q[tag_S]  # (8, n_t)
        AB = np.zeros((3, n_t))

        for i in range(n_t):
            q_i = q[:7, i]
            AB[:, i] = position(q_i, self.GP_Rs1) - self.OP_R0

        return AB

    def constraint_g(self, result, tag_S):
        """
        Calcule l'évolution de la contrainte de rotation g au cours du temps.

        g = [X_L0, Y_L0]^T @ R_0S1 @ Z_L1^S1
        Cette contrainte représente la perpendicularité entre l'axe du pivot Z1
        et les axes X0, Y0 du repère fixe. Elle doit tendre vers 0.

        Parameters
        ----------
        result : Result object
            Résultat de la simulation contenant les positions au cours du temps.
        tag_S : str
            Tag du solide concerné par cette interaction.

        Returns
        -------
        g : np.array (2, n_t)
            Évolution de g au cours du temps.
            g[0] = X_L0 · Z1 (doit être ~0)
            g[1] = Y_L0 · Z1 (doit être ~0)
        """
        n_t = result.n_t
        q = result.q[tag_S]  # (8, n_t)
        g = np.zeros((2, n_t))

        for i in range(n_t):
            p1 = q[3:7, i]
            R_0_S1 = rotation(p1)
            Z1_dans_S0 = R_0_S1 @ self.Z1_dans_S1
            g[:, i] = self.R_L0[:, :2].T @ Z1_dans_S0

        return g

    def constraints(self, result, tag_S):
        """
        Calcule l'évolution de toutes les contraintes (AB et g) au cours du temps.

        Parameters
        ----------
        result : Result object
            Résultat de la simulation contenant les positions au cours du temps.
        tag_S : str
            Tag du solide concerné par cette interaction.

        Returns
        -------
        dict : dictionnaire contenant
            't'  : np.array (n_t,) - vecteur temps
            'AB' : np.array (3, n_t) - contrainte de translation
            'g'  : np.array (2, n_t) - contrainte de rotation
            'norm_AB' : np.array (n_t,) - norme de AB
            'norm_g'  : np.array (n_t,) - norme de g
        """
        AB = self.constraint_AB(result, tag_S)
        g = self.constraint_g(result, tag_S)

        return {
            't': result.t,
            'AB': AB,
            'g': g,
            'norm_AB': np.linalg.norm(AB, axis=0),
            'norm_g': np.linalg.norm(g, axis=0)
        }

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

        s += ".OP_R0 \t = {}\n".format(self.OP_R0)
        s += ".qs0l0 \t = {}\n".format(self.qs0l0)

        s += ".ind_q1 \t = {}\n".format(self.ind_q1)
        s += ".ind_dq1  = {}\n".format(self.ind_dq1)
        s += ".GP_Rs1  = {}\n".format(self.GP_Rs1)
        s += ".qs1l1 \t = {}\n".format(self.qs1l1)

        s += ".ind_c1_q1  = {}\n".format(self.ind_c1_q1)
        s += ".ind_c2_p1  = {}\n".format(self.ind_c2_p1)
        s += ".ind_q1_q1  = {}\n".format(self.ind_q1_q1)
        return s


class Hinge_2s(Interaction):
    """
    An interaction with Hinge behaviour.

    It's an interaction between a frame of distinct bodies.
    The both frames are at the same location and rotations limit to 1 ddl.
    If A is atached to the first body and B the second one.
    ql is the quaternion for the rotation between the frames and theta the
    rotation angle.
    The kinepatic constrains is given by :
    AB = 0
    ql = [cos(theta), sin(theta), 0, 0]

    Attributes
    ----------
    label : string
        Name given to the interaction instance.
    n_c        : int
        Number of constrans equations
    ind_c      : np.array n_c x 1
        Indexes of this interaction in algebric system equation of multibody.
    tag_S      : list of strings
        Tag of all solid imply in this interaction.
    tag_F      : list of strings
        Tag of all frame imply in this interaction.
        The first frame is linked to the first solid, the second frame to the
        second solid, etc.
    dist       : float
        Distance to fixed between the frame imply in the interaction.
    ind_q1     : np.array 8 x 1
        Indexes position of first solid imply in diferential system equation of
        multibody.
    ind_dq1    : np.array 8 x 1
        Indexes velocity of first solid imply in diferential system equation of
        multibody.
    GP_Rs1     : np.array 3 x 1
        Local coordinate of frame of the first solid.
    qs1l1      : np.array 4 x 1
        Quaternion for the local rotation of the frame of the body and the
        reference frame of the body 1.
    ind_q2     : np.array 8 x 1
        Indexes position of second solid imply in diferential system equation
        of multibody.
    ind_dq2    : np.array 8 x 1
        Indexes velocity of second solid imply in diferential system equation
        of multibody.
    GP_Rs2 : np.array 3 x 1
        Local coordinate of frame of the second solid.
    qs2l2      : np.array 4 x 1
        Quaternion for the local rotation of the frame of the body and the
        reference frame of the body 2.
    bmgt_2xiw0 : float
        Calculate with baumgarte coeficients xi and w0.
    bmgt_w02   : float
        Calculate with baumgarte coeficients xi and w0.
    """

    def __init__(self, tag_S=["tag_S1", "tag_S2"],
                 tag_F=["tag_F1", "tag_F2"], OP_R0=zer3.copy()):
        super().__init__()
        # Number of contraints equations
        self.n_c = 5
        self.ind_c = []
        # Initialize some parameters
        self.tag_S = tag_S
        self.tag_F = tag_F
        # Parameters set by the ._build() method
        self.GP_Rs1 = []
        self.qs1l1 = []

        self.ind_q2 = []
        self.ind_dq2 = []
        self.GP_Rs2 = []
        self.qs2l2 = []

        self.ind_q1_q1 = []
        self.ind_p1_p2 = []
        self.ind_p2_p1 = []
        self.ind_q2_q2 = []
        self.ind_c1_q1 = []
        self.ind_c1_q2 = []
        self.ind_c2_p1 = []
        self.ind_c2_p2 = []

        self.bmgt_2xiw0 = 0
        self.bmgt_w02 = 0

    def _build(self, solids, param, info):
        # solide 1 initialization
        s1 = solids[self.tag_S[0]]
        f1 = s1.frames[self.tag_F[0]]
        self.qs1l1 = f1.p
        self.GP_Rs1 = f1.position
        # Axe Z du repère local L1 dans le repère du solide S1 (axe du pivot)
        self.Z1_dans_S1 = rotation(self.qs1l1)[:, 2]
        # solide 2 initialization
        s2 = solids[self.tag_S[1]]
        f2 = s2.frames[self.tag_F[1]]
        self.qs2l2 = f2.p
        self.GP_Rs2 = f2.position
        # Axes X et Y du repère local L2 dans le repère du solide S2
        R_S2_L2 = rotation(self.qs2l2)
        self.X2_dans_S2 = R_S2_L2[:, 0]
        self.Y2_dans_S2 = R_S2_L2[:, 1]
        # Indexes initialization
        self.ind_c = info.n_c + np.arange(0, self.n_c)
        self.ind_q1 = s1.ind_q
        self.ind_dq1 = s1.ind_dq
        self.ind_q2 = s2.ind_q
        self.ind_dq2 = s2.ind_dq
        self.ind_q1_q1 = np.ix_(self.ind_q1[:7], self.ind_q1[:7])
        self.ind_p1_p2 = np.ix_(self.ind_q1[3:7], self.ind_q2[3:7])
        self.ind_p2_p1 = np.ix_(self.ind_q2[3:7], self.ind_q1[3:7])
        self.ind_q2_q2 = np.ix_(self.ind_q2[:7], self.ind_q2[:7])
        self.ind_c1_q1 = np.ix_(self.ind_c[:3], self.ind_q1[:7])
        self.ind_c1_q2 = np.ix_(self.ind_c[:3], self.ind_q2[:7])
        self.ind_c2_p1 = np.ix_(self.ind_c[3:], self.ind_q1[3:7])
        self.ind_c2_p2 = np.ix_(self.ind_c[3:], self.ind_q2[3:7])
        # Initialization parameters
        self.bmgt_2xiw0 = param.bmgt._2xiw0
        self.bmgt_w02 = param.bmgt._w02

    def fun(self, t, y, matrices):
        """
        Terms from Hinge_2s (kinematic) for ivp solver.

        If A is atached to the first body and B the second one.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
        AB = 0
        ql = [cos(theta), sin(theta), 0, 0]

        Complete the term B,C and D of matrices to the multibody model.
        B for the dynamic term and C, D for kinematic.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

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
        # Contrainte pivot : AB = 0 (rotule) et Z_L1 perp X_L2, Z_L1 perp Y_L2
        # with A the point defined by tag_F in Solid tag_S1
        # with B the point defined by tag_F in Solid tag_S2
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1 = self.ind_q1[:7]
        ind_q2 = self.ind_q2[:7]
        # Position, velocity and quaternion of the Solid 1 and 2 tag_S
        # Solid 1 :
        q1 = y[ind_q1]
        p1 = q1[3:]
        dq1 = y[self.ind_dq1[:7]]
        dp1 = dq1[3:]
        # Solid 2 :
        q2 = y[ind_q2]
        p2 = q2[3:]
        dq2 = y[self.ind_dq2[:7]]
        dp2 = dq2[3:]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Translations residue :
        # Indexes of translations
        ind_c = self.ind_c[:3]
        # Elongation and derivation terms
        AB = position(q2, GP_Rs2) - position(q1, GP_Rs1)
        d_AB = velocity(q2, dq2, GP_Rs2) - velocity(q1, dq1, GP_Rs1)
        # Jacobian of residue terms
        C1t = - psi_v_3D(q1, GP_Rs1)
        C2t = psi_v_3D(q2, GP_Rs2)
        # Acceleration term
        D = psi_a_3D(dq2, GP_Rs2) @ dq2 - psi_a_3D(dq1, GP_Rs1) @ dq1
        # Stabilization term
        W = self.bmgt_2xiw0 * d_AB + self.bmgt_w02 * AB
        # ----------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c1_q1] = C1t
        matrices.C[self.ind_c1_q2] = C2t
        matrices.D[ind_c] = - D - W
        # ---------------------------------------------------------------------
        # Rotations residue (Version Franck & Toni - conforme HDR eq. B.18-B.19)
        # Indexes of rotations
        ind_c = self.ind_c[3:]

        # Matrices de rotation des deux solides dans R0
        R_0_S1 = rotation(p1)  # R_0S1
        R_0_S2 = rotation(p2)  # R_0S2

        # Axes locaux exprimés dans R0
        # Z1 : axe du pivot (solide 1)
        Z1_dans_S0 = R_0_S1 @ self.Z1_dans_S1
        # X2, Y2 : axes perpendiculaires à l'axe du pivot (solide 2)
        X2_dans_S0 = R_0_S2 @ self.X2_dans_S2
        Y2_dans_S0 = R_0_S2 @ self.Y2_dans_S2

        # Contrainte g (équation B.18 du HDR)
        # g = [X_L2 · Z_L1, Y_L2 · Z_L1]^T où tous sont exprimés dans R0
        g = np.array([X2_dans_S0 @ Z1_dans_S0, Y2_dans_S0 @ Z1_dans_S0])

        # Jacobiennes chi_1 (équation B.19)
        qui_1_Z1 = khi_1(p1, self.Z1_dans_S1)  # chi_1(p1, Z_L1^S1)
        qui_2_X2 = khi_1(p2, self.X2_dans_S2)  # chi_1(p2, X_L2^S2)
        qui_2_Y2 = khi_1(p2, self.Y2_dans_S2)  # chi_1(p2, Y_L2^S2)

        # Jacobienne C1r par rapport à p1 (équation B.19)
        # G1 = [X2, Y2]^T @ chi_1(p1, Z_L1^S1)
        C1r = np.vstack([X2_dans_S0 @ qui_1_Z1, Y2_dans_S0 @ qui_1_Z1])

        # Jacobienne C2r par rapport à p2 (équation B.19)
        # G2 = Z1^T @ chi_1(p2, [X2; Y2])
        C2r = np.vstack([Z1_dans_S0 @ qui_2_X2, Z1_dans_S0 @ qui_2_Y2])

        # Dérivées des axes (pour dg et terme L)
        dZ1_dans_S0 = qui_1_Z1 @ dp1
        dX2_dans_S0 = qui_2_X2 @ dp2
        dY2_dans_S0 = qui_2_Y2 @ dp2

        # Dérivée de la contrainte dg = d/dt(g)
        dg = np.array([dX2_dans_S0 @ Z1_dans_S0 + X2_dans_S0 @ dZ1_dans_S0,
                       dY2_dans_S0 @ Z1_dans_S0 + Y2_dans_S0 @ dZ1_dans_S0])

        # Termes L (chi_2) - équation B.19
        qui_1_Z1_dot = khi_2(dp1, self.Z1_dans_S1)
        qui_2_X2_dot = khi_2(dp2, self.X2_dans_S2)
        qui_2_Y2_dot = khi_2(dp2, self.Y2_dans_S2)

        # L1 : termes associés à p1
        L1_a = np.vstack([X2_dans_S0 @ qui_1_Z1_dot,
                         Y2_dans_S0 @ qui_1_Z1_dot]) @ dp1
        L1_b = np.vstack(
            [dX2_dans_S0 @ qui_1_Z1, dY2_dans_S0 @ qui_1_Z1]) @ dp1

        # L2 : termes associés à p2
        L2_a = np.vstack([Z1_dans_S0 @ qui_2_X2_dot,
                         Z1_dans_S0 @ qui_2_Y2_dot]) @ dp2
        L2_b = np.vstack(
            [dZ1_dans_S0 @ qui_2_X2, dZ1_dans_S0 @ qui_2_Y2]) @ dp2

        # Terme L total
        L_total = L1_a + L1_b + L2_a + L2_b

        # ----------------------------------------------------------------------
        # Matrix assembly avec stabilisation de Baumgarte (section B.8 HDR)
        matrices.C[self.ind_c2_p1] = C1r
        matrices.C[self.ind_c2_p2] = C2r
        matrices.D[ind_c] = - L_total - \
            self.bmgt_2xiw0 * dg - self.bmgt_w02 * g
        return matrices

    def fun_post(self):
        pass

    def jac(self, t, y, d2q, lamb, matrices):
        """
        Jacobian of terms B, C and D from Hinge_2s (kinematic) for the ivp solver.

        If A is atached to the first body and B the second one.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
        AB = 0
        ql = [cos(theta), sin(theta), 0, 0]

        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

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
        # Jacobienne de la contrainte pivot (HDR eq. B.19)
        # with A the point defined by tag_F in Solid tag_S1
        # with B the point defined by tag_F in Solid tag_S2
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1 = self.ind_q1[:7]
        ind_q2 = self.ind_q2[:7]
        ind_dq1 = self.ind_dq1[:7]
        ind_dq2 = self.ind_dq2[:7]
        # Position, velocity, acceleration and quaternion of the Solid 1 and 2 tag_S
        # Solid 1 :
        q1 = y[ind_q1]
        p1 = q1[3:]
        dq1 = y[ind_dq1]
        dp1 = dq1[3:]
        d2q1 = d2q[ind_q1]
        d2p1 = d2q1[3:]
        # Solid 2 :
        q2 = y[ind_q2]
        p2 = q2[3:]
        dq2 = y[ind_dq2]
        dp2 = dq2[3:]
        d2q2 = d2q[ind_q2]
        d2p2 = d2q2[3:]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Translations residue :
        # Lagrange multiplier of translations
        ind_c = self.ind_c[:3]
        lamb_ = lamb[ind_c]
        # Jacobian of residue terms
        C1t = - psi_v_3D(q1, GP_Rs1)
        C2t = psi_v_3D(q2, GP_Rs2)
        dg_q1 = - jac_psi_a_3D(dq1, GP_Rs1)
        dg_q2 = jac_psi_a_3D(dq2, GP_Rs2)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1] -= jac_psi_f_3D(
            lamb_, zer3.copy(), GP_Rs1)
        matrices.jac_q[self.ind_q2_q2] += jac_psi_f_3D(
            lamb_, zer3.copy(), GP_Rs2)
        matrices.C_q[self.ind_c1_q1] = - jac_psi_a_3D(d2q1, GP_Rs1)
        matrices.C_q[self.ind_c1_q2] = jac_psi_a_3D(d2q2, GP_Rs2)
        matrices.D_q[self.ind_c1_q1] = - \
            self.bmgt_2xiw0 * dg_q1 - self.bmgt_w02 * C1t
        matrices.D_q[self.ind_c1_q2] = - \
            self.bmgt_2xiw0 * dg_q2 - self.bmgt_w02 * C2t
        matrices.D_dq[self.ind_c1_q1] = - self.bmgt_2xiw0 * C1t - 2 * dg_q1
        matrices.D_dq[self.ind_c1_q2] = - self.bmgt_2xiw0 * C2t - 2 * dg_q2
        # ---------------------------------------------------------------------
        # Rotations residue (Version Franck & Toni - conforme HDR eq. B.19)
        # Lagrange multiplier of rotations
        ind_c = self.ind_c[3:]
        lamb_ = lamb[ind_c]

        # Matrices de rotation des deux solides dans R0
        R_0_S1 = rotation(p1)
        R_0_S2 = rotation(p2)

        # Axes locaux exprimés dans R0
        Z1_dans_S0 = R_0_S1 @ self.Z1_dans_S1
        X2_dans_S0 = R_0_S2 @ self.X2_dans_S2
        Y2_dans_S0 = R_0_S2 @ self.Y2_dans_S2

        # Jacobiennes chi_1
        qui_1_Z1 = khi_1(p1, self.Z1_dans_S1)
        qui_2_X2 = khi_1(p2, self.X2_dans_S2)
        qui_2_Y2 = khi_1(p2, self.Y2_dans_S2)

        # Jacobiennes C1r et C2r
        C1r = np.vstack([X2_dans_S0 @ qui_1_Z1, Y2_dans_S0 @ qui_1_Z1])
        C2r = np.vstack([Z1_dans_S0 @ qui_2_X2, Z1_dans_S0 @ qui_2_Y2])

        # Dérivées des axes
        dZ1_dans_S0 = qui_1_Z1 @ dp1
        dX2_dans_S0 = qui_2_X2 @ dp2
        dY2_dans_S0 = qui_2_Y2 @ dp2

        # Jacobiennes chi_2 pour dg
        qui_1_Z1_dot = khi_2(dp1, self.Z1_dans_S1)
        qui_2_X2_dot = khi_2(dp2, self.X2_dans_S2)
        qui_2_Y2_dot = khi_2(dp2, self.Y2_dans_S2)

        # dg par rapport à p1
        dg_q1 = np.vstack([X2_dans_S0 @ qui_1_Z1_dot + dX2_dans_S0 @ qui_1_Z1,
                          Y2_dans_S0 @ qui_1_Z1_dot + dY2_dans_S0 @ qui_1_Z1])

        # dg par rapport à p2
        dg_q2 = np.vstack([Z1_dans_S0 @ qui_2_X2_dot + dZ1_dans_S0 @ qui_2_X2,
                          Z1_dans_S0 @ qui_2_Y2_dot + dZ1_dans_S0 @ qui_2_Y2])

        # C_q : jacobienne de C par rapport à q (pour d2q)
        d2Z1_dans_S0 = khi_2(d2p1, self.Z1_dans_S1) @ dp1 + qui_1_Z1 @ d2p1
        d2X2_dans_S0 = khi_2(d2p2, self.X2_dans_S2) @ dp2 + qui_2_X2 @ d2p2
        d2Y2_dans_S0 = khi_2(d2p2, self.Y2_dans_S2) @ dp2 + qui_2_Y2 @ d2p2

        C_q1 = np.vstack([X2_dans_S0 @ khi_2(d2p1, self.Z1_dans_S1) + dX2_dans_S0 @ qui_1_Z1,
                         Y2_dans_S0 @ khi_2(d2p1, self.Z1_dans_S1) + dY2_dans_S0 @ qui_1_Z1])
        C_q2 = np.vstack([Z1_dans_S0 @ khi_2(d2p2, self.X2_dans_S2) + dZ1_dans_S0 @ qui_2_X2,
                         Z1_dans_S0 @ khi_2(d2p2, self.Y2_dans_S2) + dZ1_dans_S0 @ qui_2_Y2])

        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C_q[self.ind_c2_p1] = C_q1
        matrices.C_q[self.ind_c2_p2] = C_q2
        matrices.D_q[self.ind_c2_p1] = - \
            self.bmgt_2xiw0 * dg_q1 - self.bmgt_w02 * C1r
        matrices.D_q[self.ind_c2_p2] = - \
            self.bmgt_2xiw0 * dg_q2 - self.bmgt_w02 * C2r
        matrices.D_dq[self.ind_c2_p1] = -self.bmgt_2xiw0 * C1r - 2 * dg_q1
        matrices.D_dq[self.ind_c2_p2] = -self.bmgt_2xiw0 * C2r - 2 * dg_q2
        return matrices

    def static(self, y, lamb, matrices):
        """
        Terms from Hinge_2s (kinematic) for static solver.

        If A is atached to the first body and B the second one.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
        AB = 0
        ql = [cos(theta), sin(theta), 0, 0]


        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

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
        # Contrainte pivot : AB = 0 (rotule) et Z_L1 perp X_L2, Z_L1 perp Y_L2
        # with A the point defined by tag_F in Solid tag_S1
        # with B the point defined by tag_F in Solid tag_S2
        # ---------------------------------------------------------------------
        # Initialization :
        # Indexes
        ind_q1 = self.ind_q1[:7]
        ind_q2 = self.ind_q2[:7]
        # Position and quaternion of the Solid 1 and 2 tag_S
        # Solid 1 :
        q1 = y[ind_q1]
        p1 = q1[3:]
        # Solid 2 :
        q2 = y[ind_q2]
        p2 = q2[3:]
        # local position of the interaction in Solid 1 and 2 tag_S
        GP_Rs1 = self.GP_Rs1
        GP_Rs2 = self.GP_Rs2
        # ---------------------------------------------------------------------
        # Translations residue :
        # Lagrange multiplier of translation
        ind_c = self.ind_c[:3]
        lamb_ = lamb[ind_c]
        # Jacobian of residue terms
        C1 = - psi_v_3D(q1, GP_Rs1)
        C2 = psi_v_3D(q2, GP_Rs2)
        # Elongation term
        AB = position(q2, GP_Rs2) - position(q1, GP_Rs1)
        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.jac_q[self.ind_q1_q1] += jac_psi_f_3D(
            lamb_, zer3.copy(), GP_Rs1)
        matrices.jac_q[self.ind_q2_q2] -= jac_psi_f_3D(
            lamb_, zer3.copy(), GP_Rs2)
        matrices.C[self.ind_c1_q1] = C1
        matrices.C[self.ind_c1_q2] = C2
        matrices.B[ind_q1] -= C1.T @ lamb_
        matrices.B[ind_q2] -= C2.T @ lamb_
        matrices.D[ind_c] = AB
        # ---------------------------------------------------------------------
        # Rotations residue (Version Franck & Toni - conforme HDR eq. B.18-B.19)
        # Lagrange multiplier of rotation
        ind_c = self.ind_c[3:]
        lamb_r = lamb[ind_c]

        # Matrices de rotation des deux solides dans R0
        R_0_S1 = rotation(p1)
        R_0_S2 = rotation(p2)

        # Axes locaux exprimés dans R0
        Z1_dans_S0 = R_0_S1 @ self.Z1_dans_S1
        X2_dans_S0 = R_0_S2 @ self.X2_dans_S2
        Y2_dans_S0 = R_0_S2 @ self.Y2_dans_S2

        # Contrainte g (équation B.18)
        g = np.array([X2_dans_S0 @ Z1_dans_S0, Y2_dans_S0 @ Z1_dans_S0])

        # Jacobiennes chi_1
        qui_1_Z1 = khi_1(p1, self.Z1_dans_S1)
        qui_2_X2 = khi_1(p2, self.X2_dans_S2)
        qui_2_Y2 = khi_1(p2, self.Y2_dans_S2)

        # Jacobienne C1r par rapport à p1
        C1r = np.vstack([X2_dans_S0 @ qui_1_Z1, Y2_dans_S0 @ qui_1_Z1])

        # Jacobienne C2r par rapport à p2
        C2r = np.vstack([Z1_dans_S0 @ qui_2_X2, Z1_dans_S0 @ qui_2_Y2])

        # ---------------------------------------------------------------------
        # Matrix assembly
        matrices.C[self.ind_c2_p1] = C1r
        matrices.C[self.ind_c2_p2] = C2r
        matrices.B[ind_q1[3:]] -= C1r.T @ lamb_r
        matrices.B[ind_q2[3:]] -= C2r.T @ lamb_r
        matrices.D[ind_c] = g
        return matrices

    def newmark(self, t, y, lamb, matrices):
        """
        Terms from Hinge_2s (kinematic) for newmark solver.

        If A is atached to the first body and B the second one.
        ql is the quaternion for the rotation between the frames and theta the
        rotation angle.
        The kinepatic constrains is given by :
        AB = 0
        ql = [cos(theta), sin(theta), 0, 0]


        B, C and D to the multibody model and their jacobians.
        B for the dynamic term and C, D for kinematic.
        jac_q, jac_dq for dynamic temr B.
        A_q, C_q, D_q for kinematic term C and D.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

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
        return self.static(y, lamb, matrices)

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
        i = Hinge_2s()
        i._copy(self)
        i.ind_c = self.ind_c
        i.bmgt_2xiw0 = self.bmgt_2xiw0
        i.bmgt_w02 = self.bmgt_w02

        i.GP_Rs1 = self.GP_Rs1
        i.qs1l1 = self.qs1l1

        i.ind_q2 = self.ind_q2
        i.ind_dq2 = self.ind_dq2
        i.GP_Rs2 = self.GP_Rs2
        i.qs2l2 = self.qs2l2

        i.ind_q1_q1 = self.ind_q1_q1
        i.ind_p1_p2 = self.ind_p1_p2
        i.ind_p2_p1 = self.ind_p2_p1
        i.ind_q2_q2 = self.ind_q2_q2
        i.ind_c1_q1 = self.ind_c1_q1
        i.ind_c1_q2 = self.ind_c1_q2
        i.ind_c2_p1 = self.ind_c2_p1
        i.ind_c2_p2 = self.ind_c2_p2
        return i

    def constraint_AB(self, result, tag_S1, tag_S2):
        """
        Calcule l'évolution de la contrainte de translation AB au cours du temps.

        AB = position(B) - position(A) où A est sur le solide 1 et B sur le solide 2.
        Cette contrainte doit tendre vers 0 pour une liaison rotule parfaite.

        Parameters
        ----------
        result : Result object
            Résultat de la simulation contenant les positions au cours du temps.
        tag_S1 : str
            Tag du premier solide.
        tag_S2 : str
            Tag du second solide.

        Returns
        -------
        AB : np.array (3, n_t)
            Évolution de AB au cours du temps (en m).
        """
        n_t = result.n_t
        q1 = result.q[tag_S1]  # (8, n_t)
        q2 = result.q[tag_S2]  # (8, n_t)
        AB = np.zeros((3, n_t))

        for i in range(n_t):
            q1_i = q1[:7, i]
            q2_i = q2[:7, i]
            AB[:, i] = position(q2_i, self.GP_Rs2) - \
                position(q1_i, self.GP_Rs1)

        return AB

    def constraint_g(self, result, tag_S1, tag_S2):
        """
        Calcule l'évolution de la contrainte de rotation g au cours du temps.

        g = [X_L2 · Z_L1, Y_L2 · Z_L1]^T où tous les vecteurs sont exprimés dans R0.
        Cette contrainte représente la perpendicularité entre l'axe du pivot Z1
        et les axes X2, Y2 du second repère. Elle doit tendre vers 0.

        Parameters
        ----------
        result : Result object
            Résultat de la simulation contenant les positions au cours du temps.
        tag_S1 : str
            Tag du premier solide (porteur de l'axe Z du pivot).
        tag_S2 : str
            Tag du second solide (porteur des axes X, Y perpendiculaires).

        Returns
        -------
        g : np.array (2, n_t)
            Évolution de g au cours du temps.
            g[0] = X_L2 · Z_L1 (doit être ~0)
            g[1] = Y_L2 · Z_L1 (doit être ~0)
        """
        n_t = result.n_t
        q1 = result.q[tag_S1]  # (8, n_t)
        q2 = result.q[tag_S2]  # (8, n_t)
        g = np.zeros((2, n_t))

        for i in range(n_t):
            p1 = q1[3:7, i]
            p2 = q2[3:7, i]

            # Matrices de rotation
            R_0_S1 = rotation(p1)
            R_0_S2 = rotation(p2)

            # Axes dans R0
            Z1_dans_S0 = R_0_S1 @ self.Z1_dans_S1
            X2_dans_S0 = R_0_S2 @ self.X2_dans_S2
            Y2_dans_S0 = R_0_S2 @ self.Y2_dans_S2

            # Contrainte de perpendicularité
            g[0, i] = X2_dans_S0 @ Z1_dans_S0
            g[1, i] = Y2_dans_S0 @ Z1_dans_S0

        return g

    def constraints(self, result, tag_S1, tag_S2):
        """
        Calcule l'évolution de toutes les contraintes (AB et g) au cours du temps.

        Parameters
        ----------
        result : Result object
            Résultat de la simulation contenant les positions au cours du temps.
        tag_S1 : str
            Tag du premier solide.
        tag_S2 : str
            Tag du second solide.

        Returns
        -------
        dict : dictionnaire contenant
            't'  : np.array (n_t,) - vecteur temps
            'AB' : np.array (3, n_t) - contrainte de translation
            'g'  : np.array (2, n_t) - contrainte de rotation
            'norm_AB' : np.array (n_t,) - norme de AB
            'norm_g'  : np.array (n_t,) - norme de g
        """
        AB = self.constraint_AB(result, tag_S1, tag_S2)
        g = self.constraint_g(result, tag_S1, tag_S2)

        return {
            't': result.t,
            'AB': AB,
            'g': g,
            'norm_AB': np.linalg.norm(AB, axis=0),
            'norm_g': np.linalg.norm(g, axis=0)
        }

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

        s += ".ind_q1_q1 \t = {}\n".format(self.ind_q1_q1)
        s += ".ind_p1_p2 \t = {}\n".format(self.ind_p1_p2)
        s += ".ind_p2_p1 \t = {}\n".format(self.ind_p2_p1)
        s += ".ind_q2_q2 \t = {}\n".format(self.ind_q2_q2)
        s += ".ind_c1_q1 \t = {}\n".format(self.ind_c1_q1)
        s += ".ind_c1_q2 \t = {}\n".format(self.ind_c1_q2)
        s += ".ind_c2_p1 \t = {}\n".format(self.ind_c2_p1)
        s += ".ind_c2_p2 \t = {}\n".format(self.ind_c2_p2)
        return s
