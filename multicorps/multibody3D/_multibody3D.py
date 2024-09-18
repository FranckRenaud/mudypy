# -*- coding: utf-8 -*-
"""
Created on Tue Oct 24 00:48:35 2023

@author: renaudf

"""
import numpy as np
import matplotlib.pyplot as plt
    # 3D
from ._utils3D import zer3, zer4, I_4, zer33, zer8, rotation, rotation_inv \
    , E_quat_minus, print_progress, position, velocity, acceleration, quat_minus
from ._solid3D import Solid
from ._interaction3D import interaction_factory
from .._model import _Model, _Result # marche pour 2D et 3D a priori

plt.rcParams['text.usetex'] = True

class Model(_Model):
    def __init__(self):
        super().__init__()
        self.kind = "3D Model"
        #self._result_class = Result

    def add_solid(self, tag_S="solid", label="solid", m=1.0, iy = zer33, G_t0=zer3, u=np.array([1,0,0]), v=np.array([0,1,0]), dq_t0 = zer3):     ##initialisation adapté à la 3D
        u = u / np.linalg.norm(u)

        if np.cross(u, v).any()  == 0 :
            print('warning : u and v collinear, default values applied')
            if u @ [0,1,0] == 0 and u @ [0,0,1] ==0 :
                v = np.array([0,1,0])
            else :
                v = np.array([[1,0,0], [0,0,-1], [0,1,0]]) @ u
        v_ort = v - (u @ v) * u
        v_ort = v_ort / np.linalg.norm(v_ort)
        w = np.cross(u, v_ort)
        mat_q = np.block([u,v_ort,w]).reshape((3,3))

        p= rotation_inv(mat_q)

        q_t0 = np.append( G_t0, p)
        q_t0 = np.append( q_t0, 0)          #### a voir
        dq_t00 = np.concatenate([dq_t0,[0,0,0,0,0]])
        self.solids[tag_S] = Solid( label=label, m=m, iy=iy, q_t0=q_t0, dq_t0=dq_t00)
        # Updating the built status of the model
        self.is_built = False

    def add_interaction(self, kind, tag_I="interaction", label="interaction", **kwargs):
        # Creation of the interaction
        self.interactions[tag_I] = interaction_factory(kind, **kwargs)
        # Updating interaction label
        self.interactions[tag_I].label = label
        # Updating the built status of the model
        self.is_built = False

    def add_frame(self, tag_S="solid", tag_F="frame", label="frame", P_t0=zer3, u=np.array([1,0,0]), v=np.array([0,1,0])):
        u = u / np.linalg.norm(u)

        if np.cross(u, v).any()  == 0 :
            print('warning : u and v collinear, default values applied')
            if u @ [0,1,0] == 0 and u @ [0,0,1] ==0 :
                v = np.array([0,1,0])
            else :
                v = np.array([[1,0,0], [0,0,-1], [0,1,0]]) @ u
        v_ort = v - (u @ v) * u
        v_ort = v_ort / np.linalg.norm(v_ort)
        w = np.cross(u, v_ort)
        mat_q = np.block([u,v_ort,w]).reshape((3,3))

        p_t0 = rotation_inv(mat_q)

        self.solids[tag_S].add_frame(tag_F=tag_F, label=label, P_t0=P_t0, p=p_t0)

    def _odefun(self, t, y):

        mat = self._matrices.copy()
        ind_q = mat.ind_q
        ind_dq = mat.ind_dq
        # update of matrices A and B
        for sol in self.solids.values():
            ind_qs = sol.ind_q
            ind_dqs = sol.ind_dq
            ind_quat = ind_qs[3:7]
            ind_L  = ind_qs[7]
            quat = y[ind_quat]
            d_quat = y[ind_dqs[3:7]]
            Eq_minus = E_quat_minus(quat)
            iy_eq = sol.iy @ Eq_minus

            mat.B[ind_quat] = - 8 * E_quat_minus(d_quat).T @ iy_eq @ d_quat
            mat.B[ind_L] = - d_quat @ d_quat - d_quat @ quat * self.param.bmgt_w0 * self.param.bmgt_xi - 0.5 * (quat @ quat - 1) * self.param.bmgt_w0**2
            mat.A[np.ix_(ind_quat,ind_quat)] = 4 * Eq_minus.T @ iy_eq
            mat.A[ind_L,ind_quat] = quat
            mat.A[ind_quat,ind_L] = quat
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
        #print(t)
        # print_progress(self, t, 3, print_adv=self.print_adv, mode="%")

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

    def _odefun_jac(self, t, y):
        pass

    def Static(self, y):        
        mat = self._matrices.copy()
        mat.F  = np.zeros((self.info.n_q, self.info.n_q))
        mat.A *= 0
        # update of matrices A and B
        for sol in self.solids.values():
            ind_qs = sol.ind_q
            ind_quat = ind_qs[3:7]
            ind_L  = ind_qs[7]
            quat = y[ind_quat]
            Lamb = y[ind_L]

            mat.B[ind_L] = quat @ quat - 1
            mat.B[ind_quat] += 2 * quat * Lamb
            mat.A[ind_L, ind_quat] = 2 * quat
            mat.A[ind_quat, ind_L] = 2 * quat
            mat.A[np.ix_(ind_quat, ind_quat)] += 2 * I_4 * Lamb

        # Sub-matrices assembly from interactions
        R_f  = mat.B.copy()
        Y    = y[mat.ind_q]
        Lamb = y[self.info.n_q:]
        for i in self.interactions.values():
            mat = i.Static(Y, Lamb, mat)
        # Matrices assembly
        matrice = np.block([[mat.A + mat.F, -mat.C.T], [mat.C, mat.ZerC]])
        vecteur = np.concatenate(( mat.B, mat.D))

        return vecteur, R_f, matrice

    def Newmark(self, t, ydy, ddy, lamb):

        mat    = self._matrices.copy()
        mat.F  = np.zeros((self.info.n_q, 2 * self.info.n_q))
        Gamma_ = mat.Gamma[0]
        Beta_  = mat.Beta[0]

        # update of matrices A and B
        for sol in self.solids.values():
            ind_qs   = sol.ind_q
            ind_qqs  = ind_qs[:7]
            ind_quat = ind_qqs[3:]
            ind_L    = ind_qs[7]
            quat       = ydy[ind_quat]
            d_quat     = ydy[sol.ind_dq[3:7]]
            dd_quat    = ddy[ind_quat]
            lamb_      = ddy[ind_L]
            Eq_minus   = E_quat_minus(quat)
            Edq_minus  = E_quat_minus(d_quat)
            Eddq_minus = E_quat_minus(dd_quat)
            iy_eq      = sol.iy @ Eq_minus
            idy_eq     = sol.iy @ Edq_minus
            J1 = zer4
            J2 = zer4
            J1[1:] = iy_eq @ d_quat
            J2[1:] = iy_eq @ dd_quat

            mat.A[np.ix_(ind_quat, ind_quat)] = 4 * Eq_minus.T @ iy_eq
            mat.A[ind_quat, ind_L]            = 2 * quat
            mat.A[ind_L, ind_quat]            = 2 * quat
            mat.B[ind_qqs]  += - mat.A[np.ix_(ind_qqs, ind_qs)] @ ddy[ind_qs]
            #mat.B[ind_quat] += - 8 * Edq_minus.T @ iy_eq @ d_quat
            mat.B[ind_L]     = - (quat @ quat - 1)

            mat.A[np.ix_(ind_qqs, ind_qqs)] *= Beta_
            mat.A[np.ix_(ind_quat, ind_quat)] += \
                + 2 * lamb_ * I_4 \
                - 4 * iy_eq.T @ Eddq_minus + 4 * quat_minus(J2) \
            #    - 8 * Edq_minus.T @  idy_eq \
            #    + 8 * Gamma_ * (Edq_minus.T @ iy_eq + quat_minus(J1))
        # Sub-matrices assembly from interactions
        for i in self.interactions.values():
            mat = i.Newmark(t, ydy, lamb, mat)
        # Matrices assembly
        matrice = np.block([[mat.A - mat.F[:, mat.ind_q] - Gamma_ * mat.F[:, mat.ind_dq], mat.C.T], [mat.C, mat.ZerC]])
        vecteur = np.concatenate((- mat.B, mat.D))
        return matrice, vecteur

    def _result_container(self):
        return Result()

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



    def base_change(self, value, tag_S, tag_F):         ##modifié pour correspondre au quaternion en 3D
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
        for ind in range(self.n_t):                 #modif rotation en série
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
                legende.append( texte )
                # Curve to be plotted
                data.append( self.position_R0(tagS, tagF) )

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
            elif kind == "Y":               ## ajout du troisième axe
                curve = data_b[ind][1, :]
            elif kind == "Z":
                curve = data_b[ind][2, :]
            leg = legende[ind] + leg2
            ax.plot(self.t, curve, label=leg)

        # Legend
        ax.legend(fontsize=self.fts-4)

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
                legende.append( texte )
                # Curve to be plotted
                data.append( self.position_R0(tagS, tagF) )

                # Plot of each curve
        for ind in range(len(data)):
            #ax.set_box_aspect([np.ptp(coord) for coord in [data[ind][0, :], data[ind][1, :], data[ind][2, :]]])
            leg = legende[ind]
            ax.plot(data[ind][0, :], data[ind][1, :], data[ind][2, :], marker="o", label=leg)

        # Legend
        if legend != "off":
            ax.legend(fontsize=self.fts-4)

class Geometry:
    def __init__(self):
        self.u = np.zeros(3)
        self.quat = np.zeros(4)
        self.base = 0
        self.q = 0
        pass


