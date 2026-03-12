# -*- coding: utf-8 -*-
"""
Created on Tue Oct 24 00:48:35 2023

@author: renaudf

"""

import numpy as np
import matplotlib.pyplot as plt
from ..model import Model as _Model
from .solid2D import Solid
from .interaction2D import interaction_factory
from .result2D import Result

plt.rcParams['text.usetex'] = True

# Some useful quantities
zer2 = np.zeros(2)
zer3 = np.zeros(3)
Id2 = np.eye(2)
V_1_0 = np.array([1., 0.])
fts = 16


class Model(_Model):
    def __init__(self):
        super().__init__()
        self.kind = "2D Model"

    def add_solid(self, tag_S="solid", G_t0=zer2, Xs=V_1_0, **kwargs):
        theta = np.arctan2(-Xs[1], Xs[0])
        q_t0 = np.append(G_t0, theta)
        self.solids[tag_S] = Solid(q_t0=q_t0, **kwargs)
        # Updating the built status of the model
        self.is_built = False

    def add_interaction(self, kind, tag_I="interaction", label="interaction", **kwargs):
        # Creation of the interaction
        self.interactions[tag_I] = interaction_factory(kind, **kwargs)
        # Updating interaction label
        self.interactions[tag_I].label = label
        # Updating the built status of the model
        self.is_built = False

    def add_frame(self, tag_S="solid", tag_F="frame", label="frame", P_t0=zer2, Xs=V_1_0):
        self.solids[tag_S].add_frame(
            tag_F=tag_F, label=label, P_t0=P_t0, Xs=Xs)

    def _odefun(self, t, y):
        mat = self._matrices.copy()
        ind_q = mat.ind_q
        ind_dq = mat.ind_dq

        # Sub-matrices assembly from interactions
        for i in self.interactions.values():
            mat = i.fun(t, y, mat)
        # Matrices assembly
        matrice = np.block([[mat.A, mat.C.T], [mat.C, mat.ZerC]])
        vecteur = np.concatenate((mat.B, mat.D))

        # d2q = inv(M) * F
        q_total = np.linalg.solve(matrice, vecteur)
        dy = np.concatenate((y[ind_dq], q_total[ind_q]))
        print(t)
        # print(dy)
        return dy

    def _odefun_jac(self, t, y):
        mat = self._matrices
        ind_q = mat.ind_q
        ind_dq = mat.ind_dq

        # Sub-matrices assembly from interactions
        for i in self.interactions.values():
            mat = i.jac(t, y, mat)
        # Matrices assembly
        matrice = np.block([[mat.A, mat.C.T], [mat.C, mat.ZerC]])
        vecteur = np.concatenate((mat.B, mat.D))

        # d2q = inv(M) * F
        q_total = np.linalg.solve(matrice, vecteur)
        dy = np.concatenate((y[ind_dq], q_total[ind_q]))
        print(t)
        # print(dy)
        return dy

    def _odefun_post(self, t, y):
        mat = self._matrices
        ind_dq = mat.ind_dq

        # mat.A[0][0] = 5
        matrice = np.block([[mat.A, mat.C.T], [mat.C, mat.ZerC]])
        vecteur = np.concatenate((mat.B, mat.D))
        q_total = np.linalg.solve(matrice, vecteur)
        dy = np.concatenate((y[ind_dq], q_total))
        Lambda = []
        contraintes = []
        return dy

    def _newmark_residual(self, t, q, dq, d2q):
        """
        Residuel et jacobienne effective pour une iteration de Newton.

        R     = A·d2q − B(q, dq)
        K_eff = β̄·A − K(q, dq) − γ̄·E(q, dq)

        β̄ et γ̄ sont stockes dans self._newmark_beta_bar / _gamma_bar
        par newmark() avant la boucle temporelle.
        """
        mat    = self._matrices.copy()
        n_q    = self.info.n_q
        ind_q  = mat.ind_q
        ind_dq = mat.ind_dq

        # Etat courant dans le format attendu par les interactions
        y = np.zeros(2 * n_q)
        y[ind_q]  = q
        y[ind_dq] = dq

        # Assemblage de B, K = jac_q, E = jac_dq
        for i in self.interactions.values():
            mat = i.fun(t, y, mat)
            mat = i.jac(t, y, mat)

        A = mat.A         # matrice de masse
        B = mat.B         # forces generalisees
        K = mat.jac_q     # ∂B/∂q
        E = mat.jac_dq    # ∂B/∂dq

        beta_bar  = self._newmark_beta_bar
        gamma_bar = self._newmark_gamma_bar

        R     = A @ d2q - B
        K_eff = beta_bar * A - K - gamma_bar * E
        return R, K_eff

    def _result_container(self):
        return Result()

    def _figure(self, ax):
        ax.xaxis.label.set_fontsize(fts)
        ax.yaxis.label.set_fontsize(fts)
        ax.title.set_fontsize(fts)
        ax.xaxis.set_tick_params(labelsize=fts - 2)
        ax.yaxis.set_tick_params(labelsize=fts - 2)

    def figure_animation(self, fig_title='Aperçu', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('X [m]')
        ax.set_ylabel('Z [m]')
        ax.set_title(title)
        self._figure(ax)
        ax.set_aspect('auto', adjustable='box')
        return fig, ax

    def draw_t0(self):
        # PLotting the solids
        fig, ax = self.figure_animation()
        ax.grid()
        for s in self.solids.values():
            s.draw_t0(ax)
        ax.legend()
        return fig, ax


class Geometry:
    def __init__(self):
        self.u = np.zeros(3)
        self.quat = np.zeros(4)
        self.base = 0
        self.q = 0
        pass