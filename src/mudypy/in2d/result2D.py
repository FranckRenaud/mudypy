# -*- coding: utf-8 -*-
"""
Created on Fri Jul 25 22:36:40 2025

@author: renaudf
"""

import numpy as np
import matplotlib.pyplot as plt
from ..result import Result as _Result
from .utils2D import rotation, position, velocity, acceleration
import matplotlib.animation as ani
# from ..model import Model


class Plot_mpl:
    def __init__(self):
        pass


class Result(_Result):
    def __init__(self):
        super().__init__()
        self.kind = "2D Result"

        # Plotting pointers
        self._plt = Plot_mpl()

    def figure_0_trajectory(self, fig_title='Trajectory', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('X [m]')
        ax.set_ylabel('Z [m]')
        ax.set_title(title)
        self._figure(ax)
        ax.set_aspect('equal', adjustable='box')
        return fig, ax

    def position_R0(self, tag_S, tag_F):
        s = self.solids[tag_S]  # Solid tag_G
        q = self.q[tag_S]       # Solid tag_G position
        GP_Rs = s.frames[tag_F].position  # Frame tag_F position in solid
        p = np.zeros((2, self.n_t))
        for ind in range(self.n_t):
            p[:, ind] = position(q[:, ind], GP_Rs)
        return p

    def velocity_R0(self, tag_S, tag_F):
        s = self.solids[tag_S]  # Solid tag_G
        q = self.q[tag_S]       # Solid tag_G position
        dq = self.dq[tag_S]      # Solid tag_G velocity
        GP_Rs = s.frames[tag_F].position  # Frame tag_F position in solid
        v = np.zeros((2, self.n_t))
        for ind in range(self.n_t):
            v[:, ind] = velocity(q[:, ind], dq[:, ind], GP_Rs)
        return v

    def acceleration_R0(self, tag_S, tag_F):
        s = self.solids[tag_S]  # Solid tag_G
        q = self.q[tag_S]       # Solid tag_G position
        dq = self.dq[tag_S]      # Solid tag_G velocity
        d2q = self.d2q[tag_S]     # Solid tag_G acceleration
        GP_Rs = s.frames[tag_F].position  # Frame tag_F position in solid
        a = np.zeros((2, self.n_t))
        for ind in range(self.n_t):
            a[:, ind] = acceleration(q[:, ind], dq[:, ind], d2q[:, ind], GP_Rs)
        return a

    def base_change(self, value, tag_S, tag_F):
        # Angle of the basis of the solid with respect to the galilean frame
        theta_G = self.q[tag_S][2, :]
        # Angle of the basis of tag_F frame with respect to the solid
        theta_P = self.solids[tag_S].frames[tag_F].theta
        # Angle of the basis of tag_F frame with respect to the galilean frame
        theta = theta_G + theta_P
        # Initialisation of the position vector of a virtual solid
        q_base = np.zeros(3)
        # Initilisation of matrices for data storage
        val = np.zeros((len(value), 2, self.n_t))
        # Base change
        for ind in range(self.n_t):
            q_base[2] = theta[ind]
            R_b0 = rotation(q_base).T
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
                texte = "{} : {} $\\in$ {} for {} ".format(
                    self.label, lab_F, lab_S, kind)
                legende.append(texte)
                # Curve to be plotted
                data.append(self.position_R0(tagS, tagF))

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
            elif kind == "Z":
                curve = data_b[ind][1, :]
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
                legende.append(texte)
                # Curve to be plotted
                data.append(self.position_R0(tagS, tagF))

        # Plot of each curve
        for ind in range(len(data)):
            leg = legende[ind]
            ax.plot(data[ind][0, :], data[ind][1, :], marker="o", label=leg)

        # Legend
        if legend != "off":
            ax.legend(fontsize=self.fts-4)

    def figure_animation(self, fig_title='Animation', title='', figsize=(16, 9)):
        fig = plt.figure(num=fig_title, figsize=figsize)
        ax = fig.subplots()
        ax.set_xlabel('X [m]')
        ax.set_ylabel('Z [m]')
        ax.set_title(title)
        self._figure(ax)
        ax.set_aspect('equal', adjustable='box')
        return fig, ax

    def draw_t0(self):
        # PLotting the solids
        fig, ax = self.figure_animation()
        ax.grid()
        for s in self.solids.values():
            s.draw_t0(ax)
        ax.legend()
        return fig, ax

    def animate(self):
        # Calcul des limites de la figure
        Nt = len(self.t)
        x_min = 0
        x_max = 0
        z_min = 0
        z_max = 0
        for key, s in self.solids.items():
            q = self.q[key]
            for f in s.frames.values():
                GP = f.position
                OP = np.zeros((2, Nt))
                for ind in range(0, Nt):
                    OP[:, ind] = position(q[:, ind], GP)
                x_min = np.min([x_min, np.min(OP[0, :])])
                x_max = np.max([x_max, np.max(OP[0, :])])
                z_min = np.min([z_min, np.min(OP[1, :])])
                z_max = np.max([z_max, np.max(OP[1, :])])

        x_moy = (x_max + x_min) / 2
        z_moy = (z_max + z_min) / 2
        dx = (x_max - x_min) / 2
        dz = (z_max - z_min) / 2
        d = np.max([dx, dz]) * 1.1

        # Création de la figure
        fig, ax = self.draw_t0()
        ax.axis('equal')
        ax.set_xlim(left=x_moy-d, right=x_moy+d)
        ax.set_ylim(bottom=z_moy-d, top=z_moy+d)

        # Stockage des pointeurs
        self._plt.ax = ax
        tmax = np.mean(self.t[1:] - self.t[:-1])
        tmax = str(np.int32(np.ceil(np.abs(np.log10(tmax)))))
        self._plt.format_titre = "t = {:." + tmax + "f}s"
        self._plt.titre = ax.set_title(self._plt.format_titre.format(0))

        # Animation
        anim = ani.FuncAnimation(fig=fig, func=self._animate_fct,
                                 frames=len(self.t)-1, interval=10)
        return anim

    def _animate_fct(self, ind_t):
        t = self.t[ind_t]
        self._plt.titre.set_text(self._plt.format_titre.format(t))
        for key, s in self.solids.items():
            q = self.q[key][:, ind_t]
            s.draw(self._plt.ax, q)
