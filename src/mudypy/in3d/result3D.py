# -*- coding: utf-8 -*-
"""
Created on Sat Jul 26 00:05:08 2025

@author: renaudf
"""

import numpy as np
import matplotlib.pyplot as plt

from ..result import Result as _Result
from .utils3D import zer8, position, velocity, acceleration, rotation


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
