# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F.RENAUD and A.DEBARBOUILLE
"""

import numpy as np
import matplotlib.pyplot as plt

from ..model import Model as _Model
from .utils3D import zer3, I_4, zer33, I_43_inf, rotation_inv, E_quat_minus, quat_minus, position
from .solid3D import Solid
from .interaction3D import interaction_factory
from .result3D import Result

plt.rcParams['text.usetex'] = True


class Model(_Model):

    def __init__(self):
        super().__init__()
        self.kind = "3D Model"
        # self._result_class = Result

    def add_solid(self, tag_S="solid", label="solid", m=1.0, iy=zer33.copy(), G_t0=zer3.copy(), u=np.array([1, 0, 0]), v=np.array([0, 1, 0]), dq_t0=zer3.copy()):
        u = u.copy() / np.linalg.norm(u)
        v = v.copy()

        if np.cross(u, v).any() == 0:
            print('warning : u and v collinear, default values applied')
            if u @ [0, 1, 0] == 0 and u @ [0, 0, 1] == 0:
                v = np.array([0, 1, 0])
            else:
                v = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]]) @ u
        v_ort = v - (u @ v) * u
        v_ort = v_ort / np.linalg.norm(v_ort)
        w = np.cross(u, v_ort)
        mat_q = np.block([u, v_ort, w]).reshape((3, 3))

        p = rotation_inv(mat_q)

        q_t0 = np.append(G_t0, p)
        q_t0 = np.append(q_t0, 0)  # a voir
        dq_t00 = np.concatenate([dq_t0, [0, 0, 0, 0, 0]])
        self.solids[tag_S] = Solid(
            label=label, m=m, iy=iy.copy(), q_t0=q_t0.copy(), dq_t0=dq_t00.copy())

        # Updating the built status of the model
        self.is_built = False

    def add_interaction(self, kind, tag_I="interaction", label="interaction", **kwargs):
        # Creation of the interaction
        self.interactions[tag_I] = interaction_factory(kind, **kwargs)
        # Updating interaction label
        self.interactions[tag_I].label = label
        # Updating the built status of the model
        self.is_built = False

    def add_frame(self, tag_S="solid", tag_F="frame", label="frame", P_t0=zer3, u=np.array([1, 0, 0]), v=np.array([0, 1, 0])):
        u = u / np.linalg.norm(u)

        if np.cross(u, v).any() == 0:
            print('warning : u and v collinear, default values applied')
            if u @ [0, 1, 0] == 0 and u @ [0, 0, 1] == 0:
                v = np.array([0, 1, 0])
            else:
                v = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]]) @ u
        v_ort = v - (u @ v) * u
        v_ort = v_ort / np.linalg.norm(v_ort)
        w = np.cross(u, v_ort)
        mat_q = np.block([u, v_ort, w]).reshape((3, 3))

        p_t0 = rotation_inv(mat_q)

        self.solids[tag_S].add_frame(
            tag_F=tag_F, label=label, P_t0=P_t0, p=p_t0)

    def _odefun(self, t, y):
        """
        Compute the variation of state vector.

        Dynamic equations :
        [A  C.T] . {d2q } = {B}
        [C  0  ]   {Lamb}   {D}
        Lamb : Lagrange multiplier.
        d2q  : second derivation of state vector.

        The state vector and this derivation are given by :
            y = [ q]    and     dy = [ dq]
                [dq]                 [d2q]

        d2q is obtained by solving dynamic equation.
        Firstly, _odefun update the inertial part of mass matrix A and inertial
        acceleration in force vector B.
        Then, compute interaction contribution in B.
        Define block matrix and block vector of dynamic equation.
        Finaly, solve the dynamic equation and return dy.

        Parameters
        ----------
        t : float
            Time instant.
        y : np.array
            State vector with position and velocity.

        Returns
        -------
        dy : np.array
            The variation of state vector.

        """
        mat = self._matrices.copy()
        bmgt_2xiw0 = self.param.bmgt._2xiw0
        bmgt_w02 = self.param.bmgt._w02

        ind_q = mat.ind_q
        ind_dq = mat.ind_dq
        # update of matrices A and B
        for sol in self.solids.values():
            ind_qs = sol.ind_q
            ind_dqs = sol.ind_dq
            ind_quat = ind_qs[3:7]
            ind_L = ind_qs[7]

            quat = y[ind_quat]
            d_quat = y[ind_dqs[3:7]]
            Eq_minus = E_quat_minus(quat)
            iy_eq = sol.iy @ Eq_minus

            mat.B[ind_quat] = - 8 * E_quat_minus(d_quat).T @ iy_eq @ d_quat
            mat.B[ind_L] =                                                 \
                - 2 * d_quat @ d_quat                                         \
                - 2 * d_quat @ quat * bmgt_2xiw0 - (quat @ quat - 1) * bmgt_w02

            mat.A[np.ix_(ind_quat, ind_quat)] = 4 * Eq_minus.T @ iy_eq
            mat.A[ind_L, ind_quat] = 2 * quat
            mat.A[ind_quat, ind_L] = 2 * quat
        # Sub-matrices assembly from interactions
        for i in self.interactions.values():
            mat = i.fun(t, y, mat)
        # Matrices assembly
        matrice = np.block([[mat.A, mat.C.T], [mat.C, mat.ZerC]])
        vecteur = np.concatenate((mat.B, mat.D))
        # d2q = inv(M) * F
        q_total = np.linalg.solve(matrice, vecteur)
        dy = np.concatenate((y[ind_dq], q_total[ind_q]))

        # display of calculation progress
        print(f"\rProgression : {round(t * 1000, 5)}ms", end="", flush=True)

        return dy

    def _odefun_post(self, t, y):
        mat = self._matrices
        ind_dq = mat.ind_dq

        matrice = np.block([[mat.A, mat.C.T], [mat.C, mat.ZerC]])
        vecteur = np.concatenate((mat.B, mat.D))
        q_total = np.linalg.solve(matrice, vecteur)
        dy = np.concatenate((y[ind_dq], q_total))
        Lambda = []
        contraintes = []
        return dy

    def compute_lambda(self, result):
        """
        Calcule les multiplicateurs de Lagrange (efforts de liaison) en post-traitement.

        Les lambda sont recalculés à partir des positions et vitesses stockées
        dans le résultat, en résolvant le système dynamique à chaque instant.

        Parameters
        ----------
        result : Result object
            Résultat de la simulation contenant q, dq, t.

        Returns
        -------
        lamb : np.array (n_c, n_t)
            Multiplicateurs de Lagrange au cours du temps.
            Pour une liaison pivot : lamb[ind_c[:3]] = forces, lamb[ind_c[3:]] = moments.
        """
        t = result.t
        n_t = len(t)
        n_q = self.info.n_q
        n_c = self.info.n_c

        lamb = np.zeros((n_c, n_t))
        bmgt_2xiw0 = self.param.bmgt._2xiw0
        bmgt_w02 = self.param.bmgt._w02

        for ind in range(n_t):
            # Reconstruire y = [q, dq] à cet instant
            y = np.zeros(2 * n_q)
            for tag_S, solid in self.solids.items():
                ind_q_s = solid.ind_q
                ind_dq_s = solid.ind_dq
                y[ind_q_s] = result.q[tag_S][:, ind]
                y[ind_dq_s] = result.dq[tag_S][:, ind]

            # Copie des matrices
            mat = self._matrices.copy()

            # Contribution des solides (inertie)
            for solid in self.solids.values():
                ind_qs = solid.ind_q
                ind_dqs = solid.ind_dq
                ind_quat = ind_qs[3:7]
                ind_L = ind_qs[7]

                quat = y[ind_quat]
                d_quat = y[ind_dqs[3:7]]
                Eq_minus = E_quat_minus(quat)
                iy_eq = solid.iy @ Eq_minus

                mat.B[ind_quat] = -8 * E_quat_minus(d_quat).T @ iy_eq @ d_quat
                mat.B[ind_L] = -2 * d_quat @ d_quat \
                               - 2 * d_quat @ quat * bmgt_2xiw0 \
                               - (quat @ quat - 1) * bmgt_w02

                mat.A[np.ix_(ind_quat, ind_quat)] = 4 * Eq_minus.T @ iy_eq
                mat.A[ind_L, ind_quat] = 2 * quat
                mat.A[ind_quat, ind_L] = 2 * quat

            # Contribution des interactions
            for inter in self.interactions.values():
                mat = inter.fun(t[ind], y, mat)

            # Résoudre le système complet
            matrice = np.block([[mat.A, mat.C.T], [mat.C, mat.ZerC]])
            vecteur = np.concatenate((mat.B, mat.D))
            q_total = np.linalg.solve(matrice, vecteur)

            # Extraire les lambda
            lamb[:, ind] = q_total[n_q:]

        # Stocker dans result pour utilisation ultérieure
        result.lamb = lamb

        return lamb

    def get_efforts_liaison(self, result, tag_I):
        """
        Récupère les efforts (forces et moments) dans une liaison.

        Parameters
        ----------
        result : Result object
            Résultat de la simulation (doit contenir lamb, sinon compute_lambda est appelé).
        tag_I : str
            Tag de l'interaction (liaison).

        Returns
        -------
        dict : dictionnaire contenant
            't'         : np.array (n_t,) - vecteur temps
            'F'         : np.array (3, n_t) - forces de liaison dans R0 [N]
            'M'         : np.array (3, n_t) - moments de liaison dans R0 [N.m]
            'norm_F'    : np.array (n_t,) - norme des forces [N]
            'norm_M'    : np.array (n_t,) - norme des moments [N.m]
            'lambda_t'  : np.array (3, n_t) - lambda de translation
            'lambda_r'  : np.array (2, n_t) - lambda de rotation (pour pivot)
        """
        # Calculer les lambda si pas déjà fait
        if not hasattr(result, 'lamb'):
            print("Calcul des multiplicateurs de Lagrange...")
            self.compute_lambda(result)

        t = result.t
        n_t = len(t)

        # Récupérer l'interaction
        inter = self.interactions[tag_I]
        ind_c = inter.ind_c

        # Identifier le type de liaison
        class_name = inter.__class__.__name__

        if class_name in ['Hinge_1sFix', 'Hinge_2s']:
            # Pivot : 3 contraintes de translation + 2 de rotation
            lambda_t = result.lamb[ind_c[:3], :]  # Forces (3, n_t)
            lambda_r = result.lamb[ind_c[3:], :]  # Moments projetés (2, n_t)

            # Forces directement dans R0
            F = lambda_t.copy()

            # Reconstruire le moment dans R0
            R_L0 = inter.R_L0
            X_L0 = R_L0[:, 0]
            Y_L0 = R_L0[:, 1]

            M = np.zeros((3, n_t))
            for ind in range(n_t):
                M[:, ind] = lambda_r[0, ind] * X_L0 + lambda_r[1, ind] * Y_L0

        elif class_name in ['Spherical_1sFix', 'Spherical_2s']:
            # Rotule : 3 contraintes de translation seulement
            lambda_t = result.lamb[ind_c, :]  # Forces (3, n_t)
            lambda_r = np.zeros((0, n_t))     # Pas de moments contraints

            F = lambda_t.copy()
            M = np.zeros((3, n_t))

        else:
            raise ValueError(f"Type d'interaction non supporté: {class_name}")

        return {
            't': t,
            'F': F,
            'M': M,
            'norm_F': np.linalg.norm(F, axis=0),
            'norm_M': np.linalg.norm(M, axis=0),
            'lambda_t': lambda_t,
            'lambda_r': lambda_r
        }

    def compute_constraint_AB(self, result, tag_I):
        """
        Calcule la contrainte de translation AB pour une liaison.

        AB = position(B) - position(A) doit tendre vers 0.

        Parameters
        ----------
        result : Result object
            Résultat de la simulation.
        tag_I : str
            Tag de l'interaction (liaison).

        Returns
        -------
        AB : np.array (3, n_t)
            Vecteur AB au cours du temps [m].
        """
        inter = self.interactions[tag_I]
        class_name = inter.__class__.__name__
        n_t = result.n_t
        AB = np.zeros((3, n_t))

        if class_name in ['Hinge_1sFix', 'Spherical_1sFix']:
            tag_S = inter.tag_S
            GP_Rs = inter.GP_Rs1
            OP_R0 = inter.OP_R0
            for i in range(n_t):
                q = result.q[tag_S][:7, i]
                AB[:, i] = position(q, GP_Rs) - OP_R0

        elif class_name in ['Hinge_2s', 'Spherical_2s']:
            tag_S1, tag_S2 = inter.tag_S[0], inter.tag_S[1]
            GP_Rs1, GP_Rs2 = inter.GP_Rs1, inter.GP_Rs2
            for i in range(n_t):
                q1 = result.q[tag_S1][:7, i]
                q2 = result.q[tag_S2][:7, i]
                AB[:, i] = position(q2, GP_Rs2) - position(q1, GP_Rs1)

        else:
            raise ValueError(f"Type d'interaction non supporté: {class_name}")

        return AB

    def compute_constraint_g(self, result, tag_I):
        """
        Calcule la contrainte de rotation g pour une liaison pivot.

        g représente la perpendicularité entre l'axe du pivot et les axes
        perpendiculaires. Elle doit tendre vers 0.

        Parameters
        ----------
        result : Result object
            Résultat de la simulation.
        tag_I : str
            Tag de l'interaction (liaison pivot).

        Returns
        -------
        g : np.array (2, n_t)
            Contrainte de perpendicularité au cours du temps.
            g[0] = X · Z (doit être ~0)
            g[1] = Y · Z (doit être ~0)
        """
        from .utils3D import rotation

        inter = self.interactions[tag_I]
        class_name = inter.__class__.__name__
        n_t = result.n_t
        g = np.zeros((2, n_t))

        if class_name == 'Hinge_1sFix':
            tag_S = inter.tag_S
            Z1_dans_S1 = inter.Z1_dans_S1
            R_L0 = inter.R_L0
            for i in range(n_t):
                p = result.q[tag_S][3:7, i]
                Z1_dans_R0 = rotation(p) @ Z1_dans_S1
                g[:, i] = R_L0[:, :2].T @ Z1_dans_R0

        elif class_name == 'Hinge_2s':
            tag_S1, tag_S2 = inter.tag_S[0], inter.tag_S[1]
            Z1_dans_S1 = inter.Z1_dans_S1
            X2_dans_S2 = inter.X2_dans_S2
            Y2_dans_S2 = inter.Y2_dans_S2
            for i in range(n_t):
                p1 = result.q[tag_S1][3:7, i]
                p2 = result.q[tag_S2][3:7, i]
                Z1 = rotation(p1) @ Z1_dans_S1
                X2 = rotation(p2) @ X2_dans_S2
                Y2 = rotation(p2) @ Y2_dans_S2
                g[0, i] = X2 @ Z1
                g[1, i] = Y2 @ Z1

        else:
            raise ValueError(f"Type d'interaction non supporté pour g: {class_name}. "
                             "Utilisez Hinge_1sFix ou Hinge_2s.")

        return g

    def get_constraints(self, result, tag_I):
        """
        Calcule toutes les contraintes (AB et g) pour une liaison.

        Parameters
        ----------
        result : Result object
            Résultat de la simulation.
        tag_I : str
            Tag de l'interaction (liaison).

        Returns
        -------
        dict : dictionnaire contenant
            't'       : np.array (n_t,) - vecteur temps
            'AB'      : np.array (3, n_t) - contrainte de translation [m]
            'norm_AB' : np.array (n_t,) - norme de AB [m]
            'g'       : np.array (2, n_t) - contrainte de rotation (si pivot)
            'norm_g'  : np.array (n_t,) - norme de g (si pivot)
        """
        inter = self.interactions[tag_I]
        class_name = inter.__class__.__name__

        AB = self.compute_constraint_AB(result, tag_I)

        result_dict = {
            't': result.t,
            'AB': AB,
            'norm_AB': np.linalg.norm(AB, axis=0)
        }

        # Ajouter g si c'est un pivot
        if class_name in ['Hinge_1sFix', 'Hinge_2s']:
            g = self.compute_constraint_g(result, tag_I)
            result_dict['g'] = g
            result_dict['norm_g'] = np.linalg.norm(g, axis=0)

        return result_dict

    def _odefun_jac(self, t, y):
        pass

    def _static_fun(self, y):
        """
        Compute the jacobian of static equations and force vectors.

        Static equations :
        K(q) + F0(t) - G^t.lamb = 0
        g(q)                    = 0
        q  : state vector in position.

        Firstly, _static update the inertial part of mass matrix A.
        The resi_f variable is the force vector B is initialize with weigth
        contribution.
        Then, compute interaction contribution in B.
        Define block matrix matrice and block vector of dynamic equation resi.

        Parameters
        ----------
        y : np.array
            state vector in position.

        Returns
        -------
        resi    : np.array
            Residu of complet static equations.
        matrice : np.array
            jacobian of static equations.
        resi_f  : np.array
            Residu of partial static equations.
            the contribution of stiffness K is ignored.

        """
        mat = self._matrices.copy()
        mat.A *= 0
        # update of matrices A and B
        for sol in self.solids.values():
            ind_qs = sol.ind_q
            ind_quat = ind_qs[3:7]
            ind_L = ind_qs[7]

            quat = y[ind_quat]
            lamb = y[ind_L]

            mat.B[ind_L] = quat @ quat - 1
            mat.B[ind_quat] += 2 * quat * lamb
            mat.A[ind_L, ind_quat] = 2 * quat
            mat.A[ind_quat, ind_L] = 2 * quat
            mat.A[np.ix_(ind_quat, ind_quat)] += 2 * I_4 * lamb

        # Sub-matrices assembly from interactions
        resi_f = np.concatenate((mat.B.copy(), mat.D.copy()))
        y_iterac = y[mat.ind_q]
        lamb = y[self.info.n_q:]
        for i in self.interactions.values():
            mat = i.static(y_iterac, lamb, mat)
        # Matrices assembly
        matrice = np.block([[mat.A + mat.jac_q, -mat.C.T], [mat.C, mat.ZerC]])
        resi = np.concatenate((mat.B, mat.D))

        return resi, matrice, resi_f

    def _newmark(self, t, y, d2q, lamb):
        """
        Compute the residu of dynamic equation and it jacobian.

        Dynamic equations :
        A.d2q - F(q, dq) + G^t.lamb = 0
        g(q)                        = 0
        Lamb : Lagrange multiplier
        q, dq, d2q  : state vector and it derivations

        Firstly, _newmark update the inertial part of mass matrix A and
        inertial acceleration in force vector B.
        Then, compute interaction contribution in B.
        Define block matrix and block vector of dynamic equation.
        Finaly, solve the dynamic equation and return dy.

        Parameters
        ----------
        t : float
            Time instant.
        y : np.array
            State vector with position and velocity.
        d2q : np.array
            Second derivation of state vector in position.
        lamb : np.array
            Lagrange multipliers.

        Returns
        -------
        resi    : np.array
            Residu of complet static equations.
        matrice : np.array
            jacobian of static equations.

        """
        # ---------------------------------------------------------------------
        # Initialization :
        # Parameters and matrices structure
        mat = self._matrices.copy()
        _gamma = self.param.newmark._gamma
        _beta = self.param.newmark._beta

        # update of matrices A and B
        # B is dynamic contribution and A the jacobian of mass contribution of dynamic equation
        for sol in self.solids.values():
            ind_qs = sol.ind_q
            ind_qqs = ind_qs[:7]
            ind_x = ind_qqs[:3]
            ind_quat = ind_qqs[3:]
            ind_L = ind_qs[7]

            quat = y[ind_quat]
            dquat = y[sol.ind_dq[3:7]]
            d2quat = d2q[ind_quat]
            lamb_ = d2q[ind_L]

            Eq_minus = E_quat_minus(quat)
            Edq_minus = E_quat_minus(dquat)
            iy_eq = sol.iy @ Eq_minus
            quat_norm = quat @ quat
            G_quat = 2 * quat
            G_quat.shape = (1, 4)
            Inertie = 4 * Eq_minus.T @ iy_eq

            mat.B[ind_x] -= sol.m * d2q[ind_x]
            mat.B[ind_quat] -= Inertie @ d2quat + 8 * \
                Edq_minus.T @ iy_eq @ dquat + G_quat[0] * lamb_
            mat.B[ind_L] -= quat_norm - 1

            mat.A_q[np.ix_(ind_x, ind_x)] = _beta * mat.A[np.ix_(ind_x, ind_x)]
            mat.A_q[ind_quat, ind_L] = G_quat.copy()
            mat.A_q[ind_L, ind_quat] = G_quat.copy()
            mat.A_q[np.ix_(ind_quat, ind_quat)] +=                            \
                _beta * Inertie                                               \
                + 2 * lamb_                                                   \
                + lamb_ / quat_norm * (I_4 - G_quat.T @ G_quat)               \
                - 4 * iy_eq.T @ E_quat_minus(d2quat)                      \
                + 4 * quat_minus(I_43_inf @ iy_eq @ d2quat)               \
                - 8 * Edq_minus.T @  sol.iy @ Edq_minus                       \
                + 8 * _gamma * (Edq_minus.T @ iy_eq
                                + quat_minus(I_43_inf @ iy_eq @ dquat))
        # Sub-matrices assembly from interactions
        for i in self.interactions.values():
            mat = i.newmark(t, y, lamb, mat)
        # Matrices assembly
        matrice = np.block(
            [[mat.A_q - mat.jac_q - _gamma * mat.jac_dq, mat.C.T], [mat.C, mat.ZerC]])
        resi = np.concatenate((- mat.B, mat.D))
        return matrice, resi

    def _result_container(self):
        return Result()

    def draw_t0(self, keys=[], text_size=10):
        if keys == []:
            keys = list(self.solids.keys())
        ax = []
        ax.append(plt.figure(1).add_subplot(projection='3d'))
        ax[-1].set_xlabel('X')
        ax[-1].set_ylabel('Y')
        ax[-1].set_zlabel('Z')
        ind_avd, ind_avg, ind_ard, ind_arg, ind_av, ind_ar = (0,) * 6
        mx, Mx, my, My, mz, Mz = (0,) * 6
        for ind, s in enumerate(self.solids.values()):
            pos = np.zeros((3, 2 * len(s.frames)))
            q = s.q_t0[:7]
            label_ = s.label
            for jnd, f in enumerate(s.frames.values()):
                pos[:, 2 * jnd] = np.round(position(q, f.position), 3)
                pos[:, 2 * jnd + 1] = np.round(q[:3], 3)
            if label_ in keys:
                ax[-1].plot(pos[0, :], pos[1, :], pos[2, :], s.graph.style,
                            color=s.graph.color, linewidth=1, markersize=s.graph.m_size, label=label_)
                ax[-1].text(pos[0, 0], pos[1, 0], pos[2, 0],
                            label_, fontsize=text_size)
            mx, Mx = min(mx, np.min(pos[0, :])), max(Mx, np.max(pos[0, :]))
            my, My = min(my, np.min(pos[1, :])), max(My, np.max(pos[1, :]))
            mz, Mz = min(mz, np.min(pos[2, :])), max(Mz, np.max(pos[2, :]))
        ax[-1].set(xlim=(mx, Mx), ylim=(my, My), zlim=(mz, Mz))
        ax[-1].axis('equal')
        return ax


class Geometry:
    def __init__(self):
        self.u = np.zeros(3)
        self.quat = np.zeros(4)
        self.base = 0
        self.q = 0
        pass
