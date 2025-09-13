# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F.RENAUD and A.DEBARBOUILLE
"""

import numpy as np
import matplotlib.pyplot as plt

from ..model import Model as _Model
from ..result import Result as _Result
from .utils3D import zer3, I_4, zer33, zer8, I_43_inf, \
    rotation_inv, E_quat_minus, quat_minus, position, velocity, acceleration, rotation
from .solid3D import Solid
from .interaction3D import interaction_factory

plt.rcParams['text.usetex'] = True


class Model(_Model):

    def __init__(self):
        super().__init__()
        self.kind = "3D Model"
        # self._result_class = Result

    def add_solid(self, tag_S="solid", label="solid", m=1.0, iy=zer33.copy(), G_t0=zer3.copy(), u=np.array([1, 0, 0]), v=np.array([0, 1, 0]), dq_t0=zer3.copy()):
        u = u.copy() / np.linalg.norm(u)
        v = v.copy()

        if np.cross(u, v).any()  == 0:
            print('warning : u and v collinear, default values applied')
            if u @ [0, 1, 0] == 0 and u @ [0, 0, 1] == 0:
                v = np.array([0, 1, 0])
            else:
                v = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]]) @ u
        v_ort = v - (u @ v) * u
        v_ort = v_ort / np.linalg.norm(v_ort)
        w     = np.cross(u, v_ort)
        mat_q = np.block([u, v_ort, w]).reshape((3, 3))

        p = rotation_inv(mat_q)

        q_t0 = np.append( G_t0, p)
        q_t0 = np.append( q_t0, 0)  # a voir
        dq_t00 = np.concatenate([dq_t0, [0, 0, 0, 0, 0]])
        self.solids[tag_S] = Solid(label=label, m=m, iy=iy.copy(), q_t0=q_t0.copy(), dq_t0=dq_t00.copy())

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

        if np.cross(u, v).any()  == 0:
            print('warning : u and v collinear, default values applied')
            if u @ [0, 1, 0] == 0 and u @ [0, 0, 1] == 0:
                v = np.array([0, 1, 0])
            else:
                v = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]]) @ u
        v_ort = v - (u @ v) * u
        v_ort = v_ort / np.linalg.norm(v_ort)
        w     = np.cross(u, v_ort)
        mat_q = np.block([u, v_ort, w]).reshape((3, 3))

        p_t0 = rotation_inv(mat_q)

        self.solids[tag_S].add_frame(
            tag_F=tag_F, label=label, P_t0=P_t0, p=p_t0)

    def _odefun(self, t, y):
        """
        Compute the variation of state vector.

        Dynamic equations :
        [A  C.T].[d2q ] = [B]
        [C  0  ] [Lamb]   [D]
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
        mat    = self._matrices.copy()
        bmgt_2xiw0 = self.param.bmgt._2xiw0
        bmgt_w02 = self.param.bmgt._w02


        ind_q  = mat.ind_q
        ind_dq = mat.ind_dq
        # update of matrices A and B
        for sol in self.solids.values():
            ind_qs   = sol.ind_q
            ind_dqs  = sol.ind_dq
            ind_quat = ind_qs[3:7]
            ind_L    = ind_qs[7]

            quat     = y[ind_quat]
            d_quat   = y[ind_dqs[3:7]]
            Eq_minus = E_quat_minus(quat)
            iy_eq    = sol.iy @ Eq_minus

            mat.B[ind_quat] = - 8 * E_quat_minus(d_quat).T @ iy_eq @ d_quat
            mat.B[ind_L]    =                                                 \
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
        dy      = np.concatenate((y[ind_dq], q_total[ind_q]))

        # display of calculation progress
        print(f"\rProgression : {round(t * 1000, 5)}ms", end="", flush=True)

        return dy

    def _odefun_post(self, t, y):
        mat    = self._matrices
        ind_dq = mat.ind_dq

        matrice     = np.block([[mat.A, mat.C.T], [mat.C, mat.ZerC]])
        vecteur     = np.concatenate((mat.B, mat.D))
        q_total     = np.linalg.solve(matrice, vecteur)
        dy          = np.concatenate((y[ind_dq], q_total))
        Lambda      = []
        contraintes = []
        return dy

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
        mat    = self._matrices.copy()
        mat.A *= 0
        # update of matrices A and B
        for sol in self.solids.values():
            ind_qs   = sol.ind_q
            ind_quat = ind_qs[3:7]
            ind_L    = ind_qs[7]

            quat = y[ind_quat]
            lamb = y[ind_L]

            mat.B[ind_L]                       = quat @ quat - 1
            mat.B[ind_quat]                   += 2 * quat * lamb
            mat.A[ind_L, ind_quat]             = 2 * quat
            mat.A[ind_quat, ind_L]             = 2 * quat
            mat.A[np.ix_(ind_quat, ind_quat)] += 2 * I_4 * lamb

        # Sub-matrices assembly from interactions
        resi_f = np.concatenate(( mat.B.copy(), mat.D.copy()))
        y_iterac = y[mat.ind_q]
        lamb   = y[self.info.n_q:]
        for i in self.interactions.values():
            mat = i.static(y_iterac, lamb, mat)
        # Matrices assembly
        matrice = np.block([[mat.A + mat.jac_q, -mat.C.T], [mat.C, mat.ZerC]])
        resi = np.concatenate(( mat.B, mat.D))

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
        mat    = self._matrices.copy()
        _gamma = self.param.newmark._gamma
        _beta  = self.param.newmark._beta

        # update of matrices A and B
        # B is dynamic contribution and A the jacobian of mass contribution of dynamic equation
        for sol in self.solids.values():
            ind_qs   = sol.ind_q
            ind_qqs  = ind_qs[:7]
            ind_x    = ind_qqs[:3]
            ind_quat = ind_qqs[3:]
            ind_L    = ind_qs[7]

            quat    = y[ind_quat]
            dquat  = y[sol.ind_dq[3:7]]
            d2quat = d2q[ind_quat]
            lamb_   = d2q[ind_L]

            Eq_minus   = E_quat_minus(quat)
            Edq_minus  = E_quat_minus(dquat)
            iy_eq      = sol.iy @ Eq_minus
            quat_norm = quat @ quat
            G_quat = 2 * quat
            G_quat.shape = (1, 4)
            Inertie = 4 * Eq_minus.T @ iy_eq

            mat.B[ind_x]    -= sol.m * d2q[ind_x]
            mat.B[ind_quat] -= Inertie @ d2quat + 8 * Edq_minus.T @ iy_eq @ dquat + G_quat[0] * lamb_
            mat.B[ind_L]    -= quat_norm - 1

            mat.A_q[np.ix_(ind_x, ind_x)]        = _beta * mat.A[np.ix_(ind_x, ind_x)]
            mat.A_q[ind_quat, ind_L]             = G_quat.copy()
            mat.A_q[ind_L, ind_quat]             = G_quat.copy()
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
        resi    = np.concatenate((- mat.B, mat.D))
        return matrice, resi

    def _result_container(self):
        return Result()

    def draw_t0(self, keys=[], text_size=10):
        if keys == []:
            keys = list(self.solids.keys())
        ax      = []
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
                ax[-1].plot(pos[0, :], pos[1, :], pos[2, :], s.graph.style, color=s.graph.color, linewidth=1, markersize=s.graph.m_size, label=label_)
                ax[-1].text(pos[0, 0], pos[1, 0], pos[2, 0], label_, fontsize=text_size)
            mx, Mx = min(mx, np.min(pos[0, :])), max(Mx, np.max(pos[0, :]))
            my, My = min(my, np.min(pos[1, :])), max(My, np.max(pos[1, :]))
            mz, Mz = min(mz, np.min(pos[2, :])), max(Mz, np.max(pos[2, :]))
        ax[-1].set(xlim=(mx, Mx), ylim=(my, My), zlim=(mz, Mz))
        ax[-1].axis('equal')
        return ax


class Result(_Result):
    def position_R0(self, tag_S, tag_F):
        s = self.solids[tag_S]  # Solid tag_G
        q = self.q[tag_S]       # Solid tag_G position
        GP_Rs = s.frames[tag_F].position  # Frame tag_F position in solid
        p = np.zeros((3, self.n_t))
        for ind in range(self.n_t):
            p[:, ind] = position(q[:7, ind], GP_Rs)
        return p

    def velocity_R0(self, tag_S, tag_F):
        s  = self.solids[tag_S]  # Solid tag_G
        q  = self.q[tag_S]       # Solid tag_G position
        dq = self.dq[tag_S]      # Solid tag_G velocity
        GP_Rs = s.frames[tag_F].position  # Frame tag_F position in solid
        v = np.zeros((3, self.n_t))
        for ind in range(self.n_t):
            v[:, ind] = velocity(q[:7, ind], dq[:, ind], GP_Rs)
        return v

    def acceleration_R0(self, tag_S, tag_F):
        s   = self.solids[tag_S]  # Solid tag_G
        q   = self.q[tag_S]       # Solid tag_G position
        dq  = self.dq[tag_S]      # Solid tag_G velocity
        d2q = self.d2q[tag_S]     # Solid tag_G acceleration
        GP_Rs = s.frames[tag_F].position  # Frame tag_F position in solid
        a = np.zeros((3, self.n_t))
        for ind in range(self.n_t):
            a[:, ind] = acceleration(q[:7, ind], dq[:, ind], d2q[:, ind], GP_Rs)
        return a

    def figure_0_trajectory(self, fig_title='Trajectory', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.add_subplot(projection='3d')
        ax.set_xlabel('X [m]')
        ax.set_ylabel('Y [m]')
        ax.set_zlabel('Z [m]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    # modifié pour correspondre au quaternion en 3D
    def base_change(self, value, tag_S, tag_F):
        # Angle of the basis of the solid with respect to the galilean frame
        theta_G = self.q[tag_S][3:7, :]
        # Angle of the basis of tag_F frame with respect to the solid
        theta_P = self.solids[tag_S].frames[tag_F].q
        # Initialisation of the position vector of a virtual solid
        q_base1 = zer8
        q_base2 = zer8
        # Initilisation of matrices for data storage
        val = np.zeros((len(value), 3, self.n_t))
        # Base change
        for ind in range(self.n_t):  # modif rotation en série
            q_base1[3:7] = theta_G[ind]
            q_base2[3:7] = theta_P[ind]
            R_b0 = rotation(q_base2[3:7]).T @ rotation(q_base1[3:7]).T
            for indv in range(len(value)):
                val[indv][:, ind] = R_b0 @ value[indv][:, ind]
        return val

    def plot_position(self, ax, tag_S, tag_F, b_tag_S="gal", b_tag_F="", kind="Z"):
        legende = []
        data = []
        # Loop over the solids
        nbs = len(tag_S)
        for inds in range(nbs):
            tagS = tag_S[inds]
            s = self.solids[tagS]   # Current solid
            lab_S = s.label         # Current solid label

            # Loop over the frames
            nbf = len(tag_F[inds])
            for indf in range(nbf):
                tagF = tag_F[inds][indf]
                lab_F = s.frames[tagF].label  # Current frame label
                # legend
                texte = "{} : {} $\\in$ {} for {} ".format(self.label, lab_F, lab_S, kind)
                legende.append( texte)
                # Curve to be plotted
                data.append( self.position_R0(tagS, tagF))

        # Projection on another base if required
        if b_tag_S == "gal":
            leg2 = "in galilean basis"
            data_b = data
        else:
            # Data in base b
            data_b = self.base_change(data, b_tag_S, b_tag_F)
            # updating legend about base projection
            s = self.solids[b_tag_S]         # Current solid
            lab_S = s.label                  # Current solid label
            lab_F = s.frames[b_tag_F].label  # Current frame label
            leg2 = "in base {} $\\in$ {}".format(lab_F, lab_S)

        # Plot of each curve
        for ind in range(len(data_b)):
            if kind == "X":
                curve = data_b[ind][0, :]
            elif kind == "Y":  # ajout du troisième axe
                curve = data_b[ind][1, :]
            elif kind == "Z":
                curve = data_b[ind][2, :]
            leg = legende[ind] + leg2
            ax.plot(self.t, curve, label=leg)

        # Legend
        ax.legend(fontsize=self.fts - 4)

    def plot_trajectory(self, ax, tag_S, tag_F, legend="on"):
        legende = []
        data = []

        # Loop over the solids
        nbs = len(tag_S)
        for inds in range(nbs):
            tagS = tag_S[inds]
            s = self.solids[tagS]   # Current solid
            lab_S = s.label         # Current solid label

            # Loop over the frames
            nbf = len(tag_F[inds])
            for indf in range(nbf):
                tagF = tag_F[inds][indf]
                lab_F = s.frames[tagF].label  # Current frame label
                # legend
                texte = "{} : {} $\\in$ {}".format(self.label, lab_F, lab_S)
                legende.append( texte)
                # Curve to be plotted
                data.append( self.position_R0(tagS, tagF))

                # Plot of each curve
        for ind in range(len(data)):
            # ax.set_box_aspect([np.ptp(coord) for coord in [data[ind][0, :], data[ind][1, :], data[ind][2, :]]])
            leg = legende[ind]
            ax.plot(data[ind][0, :], data[ind][1, :],
                    data[ind][2, :], marker="o", label=leg)

        # Legend
        if legend != "off":
            ax.legend(fontsize=self.fts - 4)


class Geometry:
    def __init__(self):
        self.u = np.zeros(3)
        self.quat = np.zeros(4)
        self.base = 0
        self.q = 0
        pass
