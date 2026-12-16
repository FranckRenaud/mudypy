# -*- coding: utf-8 -*-
"""
Created on Tue Oct 24 00:48:35 2023

@author: renaudf

"""

import numpy as np
import scipy.linalg as scl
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

    def solid_add(self, tag_S="solid", label="solid", m=1.0, iy=0.01, G_t0=zer2, Xs=V_1_0):
        theta = np.arctan2(-Xs[1], Xs[0])
        q_t0 = np.append( G_t0, theta )
        self.solids[tag_S] = Solid(label=label, m=m, iy=iy, q_t0=q_t0)
        # Updating the built status of the model
        self.is_built = False

    def interaction_add(self, kind, tag_I="interaction", label="interaction", **kwargs):
        # Creation of the interaction
        self.interactions[tag_I] = interaction_factory(kind, **kwargs)
        # Updating interaction label
        self.interactions[tag_I].label = label
        # Updating the built status of the model
        self.is_built = False

    def frame_add(self, tag_S="solid", tag_F="frame", label="frame", P_t0=zer2, Xs=V_1_0):
        self.solids[tag_S].frame_add(tag_F=tag_F, label=label, P_t0=P_t0, Xs=Xs)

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

    def _assemble_jac(self, t, y, mat):
        """
        Assemble les jacobiennes analytiques de toutes les interactions dans mat.

        Remplit les champs suivants (toujours positifs, sans convention de signe) :
            mat.K_soft  (n_q × n_q) : raideur tangente des liaisons souples
            mat.E_soft  (n_q × n_q) : amortissement tangente des liaisons souples
            mat.Jc      (n_q × n_q) : raideur géométrique de réaction (liaisons rigides)
            mat.C_q     (n_c × n_q) : variation géométrique de la contrainte
            mat.D_q     (n_c × n_q) : ∂D/∂q
            mat.D_dq    (n_c × n_q) : ∂D/∂dq

        Nécessite mat.lambda_c et mat.d2q_k déjà remplis.
        """
        # K_soft, E_soft, Jc sont déjà à zéro : mat est une copie fraîche
        # de self._matrices qui n'est jamais modifiée en retour.
        for i in self.interactions.values():
            mat = i.jac(t, y, mat)
        return mat

    def _newmark_residual(self, t, q, dq, d2q):
        """
        Résidu étendu et jacobienne effective pour une itération de Newton.

        Formulation générale valable pour n_c = 0 et n_c > 0 :

            R_ext = [ A·d2q + Cᵀ·λ − B ]   taille (n_q + n_c)
                    [ C·d2q − D         ]

            K_eff = [ β̄A − K_soft + Jc − γ̄E_soft ,  Cᵀ ]
                    [ C_q + β̄C − D_q − γ̄D_dq      ,  0  ]

        Pour n_c = 0 les matrices C, D, C_q, D_q, D_dq sont de taille nulle
        et les opérations restent valides sans branchement conditionnel.
        lambda_c, gamma_bar, beta_bar lus depuis mat (copie de self._matrices).
        """
        mat = self._matrices.copy()
        n_q = self.info.n_q
        ind_q = mat.ind_q
        ind_dq = mat.ind_dq

        y = np.zeros(2 * n_q)
        y[ind_q] = q
        y[ind_dq] = dq

        # lambda_c, gamma_bar, beta_bar lus depuis mat (copiés de self._matrices)
        mat.d2q_k = d2q.copy()

        for i in self.interactions.values():
            mat = i.fun(t, y, mat)
        mat = self._assemble_jac(t, y, mat)

        A = mat.A
        B = mat.B
        C = mat.C
        D = mat.D
        lam = mat.lambda_c
        bb = mat.beta_bar
        gb = mat.gamma_bar

        R_q = A @ d2q + C.T @ lam - B
        R_c = C @ d2q - D
        R = np.concatenate([R_q, R_c])

        K_eff = np.block([
            [bb*A - mat.K_soft + mat.Jc - gb*mat.E_soft,  C.T],
            [mat.C_q + bb*C - mat.D_q - gb*mat.D_dq,      mat.ZerC],
        ])
        return R, K_eff

    def _newmark_R(self, t, q, dq, d2q):
        """
        Résidu seul pour le quasi-Newton (jac_update > 1).
        N'appelle que fun(), pas _assemble_jac() — aucune allocation matricielle.
        Lit gamma_bar, beta_bar et lambda_c depuis mat (copie de self._matrices).
        """
        mat = self._matrices.copy()
        n_q = self.info.n_q
        ind_q = mat.ind_q
        ind_dq = mat.ind_dq

        y = np.zeros(2 * n_q)
        y[ind_q] = q
        y[ind_dq] = dq

        mat.d2q_k = d2q.copy()

        for i in self.interactions.values():
            mat = i.fun(t, y, mat)

        R_q = mat.A @ d2q + mat.C.T @ mat.lambda_c - mat.B
        R_c = mat.C @ d2q - mat.D
        return np.concatenate([R_q, R_c])

    def _odefun_jac(self, t, y):
        """
        Jacobienne analytique J = df/dy pour BDF et Radau.

        Formulation générale :
            [A C^t ; C 0] X_q  = [K_soft + Jc ; D_q  - C_q]
            [A C^t ; C 0] X_dq = [E_soft      ; D_dq       ]
            J = [ 0    I   ]
                [ Jqq  Jqdq]
        """
        mat = self._matrices.copy()
        n_q = self.info.n_q
        ind_q = mat.ind_q
        ind_dq = mat.ind_dq

        # Sub-matrices assembly from interactions
        for i in self.interactions.values():
            mat = i.fun(t, y, mat)

        M_dae = np.block([[mat.A, mat.C.T], [mat.C, mat.ZerC]])
        sol = np.linalg.solve(M_dae, np.concatenate([mat.B, mat.D]))
        d2q = sol[:n_q]
        lam = -sol[n_q:]

        mat.lambda_c = lam
        mat.d2q_k = d2q
        mat = self._assemble_jac(t, y, mat)

        rhs_q = np.vstack([mat.K_soft + mat.Jc,
                           mat.D_q - mat.C_q])
        rhs_dq = np.vstack([mat.E_soft,
                            mat.D_dq])

        Jqq = np.linalg.solve(M_dae, rhs_q)[:n_q, :]
        Jqdq = np.linalg.solve(M_dae, rhs_dq)[:n_q, :]

        J = np.zeros((2*n_q, 2*n_q))
        J[np.ix_(np.arange(n_q),        ind_dq)] = np.eye(n_q)
        J[np.ix_(np.arange(n_q, 2*n_q), ind_q)] = Jqq
        J[np.ix_(np.arange(n_q, 2*n_q), ind_dq)] = Jqdq
        return J

    def _odefun_post(self, t, y):
        mat = self._matrices.copy()
        ind_dq = mat.ind_dq
        for i in self.interactions.values():
            mat = i.fun(t, y, mat)
        matrice = np.block([[mat.A, mat.C.T], [mat.C, mat.ZerC]])
        vecteur = np.concatenate((mat.B, mat.D))
        q_total = np.linalg.solve(matrice, vecteur)
        dy = np.concatenate((y[ind_dq], q_total))
        Lambda = []
        contraintes = []
        return dy

    def _static_fun(self, sol):
        """
        Résidu et jacobienne pour le solveur statique (Newton-Raphson).

        Formulation générale (n_c = 0 ou > 0) avec dq = d2q = 0 :

            R_stat = [  C^t·λ − B  ]   taille (n_q + n_c)
                     [    −D        ]

            K_stat = [ −K_soft + Jc ,  C^t ]
                     [    −D_q      ,   0  ]
        """
        mat = self._matrices.copy()
        n_q = self.info.n_q
        ind_q = mat.ind_q
        ind_dq = mat.ind_dq

        q = sol[:n_q]
        lam = sol[n_q:]

        y = np.zeros(2 * n_q)
        y[ind_q] = q          # dq = 0

        for inter in self.interactions.values():
            mat = inter.fun(0., y, mat)

        mat.lambda_c = lam
        mat.d2q_k = np.zeros(n_q)
        mat = self._assemble_jac(0., y, mat)

        R_q = mat.C.T @ lam - mat.B
        R_c = -mat.D
        R = np.concatenate([R_q, R_c])
        R_free = np.concatenate([-mat.B, np.zeros(len(R_c))])

        K_stat = np.block([
            [-mat.K_soft + mat.Jc,   mat.C.T],
            [-mat.D_q,               mat.ZerC],
        ])
        return R, K_stat, R_free

    def modal(self, q_eq=None, lam_eq=None):
        """
        Analyse aux valeurs propres non amortie, linéarisée autour de
        l'équilibre. Les modes sont normalisés par rapport à la masse.

        Retourne un ModalResult avec .freqs, .omegas, .modes, .n_modes.
        """
        self.build()
        n_q = self.info.n_q
        n_c = self.info.n_c
        ind_q = self._matrices.ind_q

        # ── 1. Équilibre statique ─────────────────────────────────────────────
        if q_eq is None or lam_eq is None:
            sol_stat = self.static(step=1000, etol=1e-10)
            q_eq = sol_stat[:n_q]
            lam_eq = sol_stat[n_q:]

        # ── 2. Assemblage des matrices tangentes à l'équilibre ────────────────
        mat = self._matrices.copy()
        y = np.zeros(2 * n_q)
        y[ind_q] = q_eq

        for inter in self.interactions.values():
            mat = inter.fun(0., y, mat)

        mat.lambda_c = lam_eq
        mat.d2q_k = np.zeros(n_q)
        mat = self._assemble_jac(0., y, mat)

        A = mat.A
        K_stat = -mat.K_soft + mat.Jc
        C = mat.C

        # ── 3. Problème aux valeurs propres augmenté ──────────────────────────
        K_aug = np.block([[K_stat, C.T],
                          [C,      mat.ZerC]])
        M_aug = np.block([[A,                     np.zeros((n_q, n_c))],
                          [np.zeros((n_c, n_q)),  mat.ZerC]])

        vals, vecs = scl.eig(K_aug, M_aug)

        # ── 4. Filtrage et tri ────────────────────────────────────────────────
        tol_imag = 1e-4
        mask = (np.isfinite(vals)
                & (np.abs(vals.imag) < tol_imag * (np.abs(vals.real) + 1e-30))
                & (vals.real > 1e-6))
        vals_phys = vals[mask].real
        vecs_phys = vecs[:n_q, mask].real

        order = np.argsort(vals_phys)
        vals_phys = vals_phys[order]
        vecs_phys = vecs_phys[:, order]

        omegas = np.sqrt(vals_phys)
        freqs = omegas / (2 * np.pi)

        # ── 5. Normalisation par rapport à la masse ───────────────────────────
        for k in range(vecs_phys.shape[1]):
            phi = vecs_phys[:, k]
            nrm = np.sqrt(phi @ A @ phi)
            if nrm > 1e-14:
                vecs_phys[:, k] /= nrm

        # ── 6. Résultat ───────────────────────────────────────────────────────
        res = ModalResult()
        res.freqs = freqs
        res.omegas = omegas
        res.modes = vecs_phys
        res.n_modes = len(freqs)
        res.q_eq = q_eq
        res.damped = False
        res.solids = {k: v.copy() for k, v in self.solids.items()}
        res.ind_q = ind_q
        return res

    def modal_damped(self, q_eq=None, lam_eq=None):
        """
        Analyse aux valeurs propres amortie exacte par formulation compagnon.

        On cherche les solutions de la forme δq = φ·e^{st} du système
        linéarisé avec amortissement et contraintes :

            (s²·M_aug − s·D_aug + K_aug) · x = 0

        La linearisation compagnon double la taille du problème :

            A_ss = [ K_aug   0     ]    B_ss = [ D_aug  -M_aug ]
                   [ 0       M_aug ]            [ M_aug   0    ]

        de taille 2(n_q + n_c) × 2(n_q + n_c).
        """
        self.build()
        n_q = self.info.n_q
        n_c = self.info.n_c
        ind_q = self._matrices.ind_q
        n_aug = n_q + n_c

        # ── 1. Équilibre statique ─────────────────────────────────────────────
        if q_eq is None or lam_eq is None:
            sol_stat = self.static(step=1000, etol=1e-10)
            q_eq = sol_stat[:n_q]
            lam_eq = sol_stat[n_q:]

        # ── 2. Assemblage des matrices à l'équilibre ──────────────────────────
        mat = self._matrices.copy()
        y = np.zeros(2 * n_q)
        y[ind_q] = q_eq

        for inter in self.interactions.values():
            mat = inter.fun(0., y, mat)

        mat.lambda_c = lam_eq
        mat.d2q_k = np.zeros(n_q)
        mat = self._assemble_jac(0., y, mat)

        A = mat.A
        K_stat = -mat.K_soft + mat.Jc
        E_soft = mat.E_soft
        C = mat.C
        ZerC = mat.ZerC
        Zer_qc = np.zeros((n_q, n_c))
        Zer_cq = np.zeros((n_c, n_q))

        # ── 3. Matrices augmentées ────────────────────────────────────────────
        M_aug = np.block([[A,      Zer_qc], [Zer_cq, ZerC]])
        D_aug = np.block([[E_soft, Zer_qc], [Zer_cq, ZerC]])
        K_aug = np.block([[K_stat, C.T], [C,      ZerC]])

        # ── 4. Formulation compagnon ──────────────────────────────────────────
        Zer_aug = np.zeros((n_aug, n_aug))
        A_ss = np.block([[K_aug,    Zer_aug],
                         [Zer_aug,  M_aug]])
        B_ss = np.block([[D_aug,   -M_aug],
                         [M_aug,    Zer_aug]])

        # ── 5. Résolution ─────────────────────────────────────────────────────
        s_vals, vecs = scl.eig(A_ss, B_ss)

        # ── 6. Filtrage des valeurs propres physiques ─────────────────────────
        # On connaît exactement le nombre de modes physiques attendus.
        n_modes_expected = n_q - n_c

        mask_stable = np.isfinite(s_vals) & (s_vals.real < 0.)

        # ── Modes oscillants : Im > 0 strict (une valeur par paire conjuguée)
        mask_osc = mask_stable & (s_vals.imag > 0.)
        s_osc = s_vals[mask_osc]
        vecs_osc = vecs[:n_q, mask_osc]
        order_osc = np.argsort(np.abs(s_osc))
        s_osc = s_osc[order_osc]
        vecs_osc = vecs_osc[:, order_osc]

        # ── Modes sur-amortis : Im = 0, deux racines réelles par mode.
        # On en attend exactement n_modes_expected - len(s_osc).
        # On prend les n_over moins négatives (plus proches de 0 = moins amorties).
        n_over = n_modes_expected - len(s_osc)
        if n_over > 0:
            mask_real = mask_stable & (s_vals.imag == 0.)
            s_real = s_vals[mask_real]
            vecs_real = vecs[:n_q, mask_real]
            order_real = np.argsort(-s_real.real)   # moins négatif en premier
            s_over = s_real[order_real[:n_over]]
            vecs_over = vecs_real[:, order_real[:n_over]]
        else:
            s_over = np.array([], dtype=complex)
            vecs_over = np.zeros((n_q, 0), dtype=complex)

        s_phys = np.concatenate([s_osc,    s_over])
        vecs_phys = np.concatenate([vecs_osc, vecs_over], axis=1)

        # ── 7. Extraction des quantités modales ───────────────────────────────
        omegas_raw = np.abs(s_phys)
        is_osc = s_phys.imag > 0.   # oscillant si Im > 0, sur-amorti sinon
        xi = np.where(is_osc,
                      -s_phys.real / (omegas_raw + 1e-30),
                      np.ones(len(s_phys)))
        omegas_d = np.where(is_osc, s_phys.imag, np.zeros(len(s_phys)))

        # ω_k non amortis précis depuis modal() (mieux conditionné)
        res_nd = self.modal(q_eq=q_eq, lam_eq=lam_eq)
        omegas_nd = res_nd.omegas
        omegas = np.array([omegas_nd[np.argmin(np.abs(omegas_nd - w))]
                           for w in omegas_raw])

        freqs = omegas / (2 * np.pi)
        freqs_d = omegas_d / (2 * np.pi)

        # ── 8. Normalisation ──────────────────────────────────────────────────
        modes_re = vecs_phys.real
        for k in range(modes_re.shape[1]):
            phi = modes_re[:, k]
            nrm = np.sqrt(np.abs(phi @ A @ phi))
            if nrm > 1e-14:
                modes_re[:, k] /= nrm

        # ── 9. Résultat ───────────────────────────────────────────────────────
        res = ModalResult()
        res.freqs = freqs
        res.omegas = omegas
        res.freqs_d = freqs_d
        res.omegas_d = omegas_d
        res.xi = xi.real
        res.modes = modes_re
        res.s_vals = s_phys
        res.n_modes = len(freqs)
        res.q_eq = q_eq
        res.damped = True
        res.solids = {k: v.copy() for k, v in self.solids.items()}
        res.ind_q = ind_q
        return res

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


# ==============================================================================
# Conteneur de résultats modaux
# ==============================================================================
class ModalResult:
    """Résultats d'une analyse aux valeurs propres."""

    def __init__(self):
        self.freqs = None   # fréquences propres non amorties [Hz]
        self.omegas = None   # pulsations propres non amorties [rad/s]
        self.modes = None   # modes propres (n_q × n_modes)
        self.n_modes = 0
        self.q_eq = None   # position d'équilibre
        self.damped = False  # True si analyse amortie
        # Champs amortis (None si damped=False)
        self.xi = None   # taux d'amortissement modal ξ_k
        self.freqs_d = None   # fréquences amorties [Hz]
        self.omegas_d = None   # pulsations amorties [rad/s]
        self.gamma_modal = None   # matrice d'amortissement modal
        self.solids = {}
        self.ind_q = None

    def print_summary(self, n=10):
        """Affiche les n premières fréquences propres."""
        if self.damped:
            print(f"\n{'Mode':>6}  {'f_0 [Hz]':>10}  {'f_d [Hz]':>10}"
                  f"  {'xi [-]':>8}  {'type':>12}")
            print("-" * 56)
            for k in range(min(n, self.n_modes)):
                f0 = self.freqs[k]
                xi = self.xi[k]
                if xi < 1.:
                    fd = self.freqs_d[k]
                    typ = "oscillant"
                    print(f"{k+1:>6d}  {f0:>10.4f}  {fd:>10.4f}"
                          f"  {xi:>8.4f}  {typ:>12}")
                else:
                    print(f"{k+1:>6d}  {f0:>10.4f}  {'---':>10}"
                          f"  {xi:>8.4f}  {'sur-amorti':>12}")
        else:
            print(f"\n{'Mode':>6}  {'f [Hz]':>12}  {'T [ms]':>10}")
            print("-" * 32)
            for k in range(min(n, self.n_modes)):
                f = self.freqs[k]
                T = 1./f * 1e3 if f > 1e-6 else np.inf
                print(f"{k+1:>6d}  {f:>12.4f}  {T:>10.2f}")

    def __repr__(self):
        tag = "amortie" if self.damped else "non amortie"
        s = f"ModalResult ({tag}) : {self.n_modes} modes physiques\n"
        s += f"  f_min = {self.freqs[0]:.4f} Hz\n"
        s += f"  f_max = {self.freqs[-1]:.4f} Hz"
        if self.damped:
            s += f"\n  xi_min = {self.xi.min():.4f}"
            s += f"\n  xi_max = {self.xi.max():.4f}"
        return s
