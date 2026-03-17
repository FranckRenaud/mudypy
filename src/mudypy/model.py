# -*- coding: utf-8 -*-
"""
Created on Fri Jul 25 22:09:33 2025

@author: F. Renaud
"""

from abc import ABC, abstractmethod
import numpy as np
import scipy.integrate as sci
import scipy.linalg as scl
from .utils import Struct, Matrices, Param


class Model(ABC):
    """Class for models."""

    def __init__(self):
        # Default parameters of the model
        self.param = Param()

        # Flag indicating whether the model is ready to run a calculation
        self.is_built = False

        # Empty dictionary of solids
        self.solids = {}

        # Empty dictionaries of interactions
        self.interactions = {}

        # Number of
        self.info = Struct()
        self.info.n_s = 0  # solids
        self.info.n_q = 0  # position dofs = Length of vector q
        self.info.n_i = 0  # interactions
        self.info.n_c = 0  # constraints = Length of vector lambda

        # Some matrices for later computation
        self._matrices = Matrices()

    @abstractmethod
    def add_solid(self):
        pass

    @abstractmethod
    def add_frame(self):
        pass

    @abstractmethod
    def add_interaction(self, kind, tag_I="interaction", label="interaction", **kwargs):
        pass

    def copy(self):
        """Abstract method : create a deep copy of the instance."""
        m = Model()
        for k, v in self.solids.items():
            m.solids[k] = v.copy()
        for k, v in self.interactions.items():
            m.interactions[k] = v.copy()

    def draw(self):
        pass

    def build(self):
        # Updating of :
        # + the indices of position dofs and velocity dofs of solids,
        # + matrices A, B, C and D
        # + geometry of the solids and scale of the 3D graphics plot
        # + interactions
        # + initial conditions

        if self.is_built is not True:
            self.param.build()
            self._build_solids()
            self._build_interactions()
            self._build_initial_conditions()

            # Updating the built status of the model
            self.is_built = True

    def _build_solids(self):
        # Number of solids in the model
        self.info.n_s = len(self.solids)
        self.info.n_q = 0  # Number of position dofs = Length of vector q

        # Initialisation of matrices A and B
        A = []
        B = []
        ind_q = []
        for s in self.solids.values():
            # List of mass matrices and gravity vectors to be concatenated
            M = s.mass()
            F = s.weight(self.param.g)
            A.append(M)
            B.append(F)
            # Indices of the position dofs of the current solid
            s.ind_q = self.info.n_q + np.arange(0, s.n_dof)
            ind_q.append(s.ind_q)
            # Updating of the total number of position dofs
            self.info.n_q += s.n_dof

        # Indices of the velocity dofs
        n_q = self.info.n_q
        for s in self.solids.values():
            s.ind_dq = n_q + s.ind_q

        # Matrices A, B, C and D
        self._matrices.A = scl.block_diag(*A)
        self._matrices.A_q = np.zeros((n_q, n_q))
        self._matrices.B = np.concatenate(B)
        self._matrices.jac_q = np.zeros((n_q, n_q))
        self._matrices.jac_dq = np.zeros((n_q, n_q))
        self._matrices.y0 = np.zeros(2 * n_q)
        self._matrices.y = np.zeros(2 * n_q)
        self._matrices.ind_q = np.concatenate(ind_q)
        self._matrices.ind_dq = n_q + self._matrices.ind_q

    def _build_interactions(self):
        # Number of interactions in the model
        self.info.n_i = len(self.interactions)
        self.info.n_c = 0  # Number of constraints = Length of vector lambda
        for i in self.interactions.values():
            i._build(self.solids, self.param, self.info)
            # Indices of the position constraints in matrix C
            i.ind_c = self.info.n_c + np.arange(0, i.n_c)
            # Updating of the total number of constraints
            self.info.n_c += i.n_c

        # Matrices A, B, C and D
        n_c = self.info.n_c
        n_q = self.info.n_q
        self._matrices.C = np.zeros((n_c, n_q))
        self._matrices.C_q = np.zeros((n_c, n_q))
        self._matrices.D = np.zeros(n_c)
        self._matrices.D_q = np.zeros((n_c, n_q))
        self._matrices.D_dq = np.zeros((n_c, n_q))
        self._matrices.ZerC = np.zeros((n_c, n_c))
        # Vecteurs partagés avec jac() pour le calcul des jacobiennes exactes
        # multiplicateurs de Lagrange courants
        self._matrices.lambda_c = np.zeros(n_c)
        # accélérations courantes (Newton)
        self._matrices.d2q_k = np.zeros(n_q)

    def _build_initial_conditions(self):
        y0 = np.zeros(2 * self.info.n_q)
        for s in self.solids.values():
            y0[s.ind_q] = s.q_t0
            y0[s.ind_dq] = s.dq_t0
        self._matrices.y0 = y0

    # @abstractmethod
    # def _static_fun(self, y):
    #     pass

    @abstractmethod
    def _odefun(self, t, y):
        pass

    @abstractmethod
    def _odefun_jac(self, t, y):
        pass

    @abstractmethod
    def _odefun_post(self, t, y):
        pass

    def ivp_solve(self, t0, tf, dt, method='RK45', max_step=np.inf, rtol=1e-3, atol=1e-6):
        """
        To complete ################################################################.

        Parameters
        ----------
        t0 : float
            Time at the initial step.
        tf : float
            Time at the final step.
        dt : float
            Duration between time step.
        method : string, optional
            Name of method of solve ivp used.
            The default is 'RK45'.
        max_step : int, optional
            maximum step forthe convergence of the iteration.
            The default is np.inf.
        rtol : float, optional
            Relative tolerencement for the convergence of the iteration.
        atol : float, optional
            Absolute tolerencement for the convergence of the iteration.

        Returns
        -------
        results : TYPE
            DESCRIPTION.

        """
        # Updating of the model before time integration
        self.build()

        # Parameters for time integration
        y0 = self._matrices.y0
        fun = self._odefun
        t_span = [t0, tf]
        t_eval = np.arange(t0, tf, dt)
        # Time integration
        sol = sci.solve_ivp(fun, t_span, y0, method=method, t_eval=t_eval,  # vectorized=False,
                            max_step=max_step, rtol=rtol, atol=atol)

        # Results post-processing
        results = self._ivp_postprocess(sol)
        return results

    def static(self, step=1000, max_conv_step=np.inf, etol=1e-3):
        """
        Solver for static analysis.

        Base on Newton-Raphson method to compute the static state.
        Convergence criteria is based on compromise between force criteria and
        displacement criteria.

        Parameters
        ----------
        step : int, optional
            Number of  step before applying the static load.
            The default is 1000.
        max_conv_step : int, optional
            maximum step for the convergence of the iteration.
            The default is np.inf.
        rtol : float, optional
            Relative tolerencement for the convergence of the iteration.
            The default is 1e-3.

        Returns
        -------
        results : _Result
            Contain the state of the static analysis.

        """
        # Updating of the model before iteration
        self.build()

        # Parameters for integration
        ind_q = self._matrices.ind_q
        y0 = self._matrices.y0[ind_q]

        # Initialisation results
        sol = np.zeros(self.info.n_q + self.info.n_c)
        sol[ind_q] = y0
        delta_W, W_free = (2, 1)

        # Iteration
        iterac = 0
        for ind in range(step):
            alp = (ind + 1) / step
            while iterac < max_conv_step and delta_W > etol * W_free:
                R, S, R_free = self._static_fun(sol)
                S_ = np.linalg.pinv(S)
                dq = - 0.8 * S_ @ R
                dq_free = - 0.8 * S_ @ R_free
                sol += dq
                delta_W = dq @ R
                W_free = alp * dq_free @ R_free
                iterac += 1
            print(f"\rProgression : {
                  round((ind + 1) / step * 100, 1)}%", end="", flush=True)
        # Results post-processing
        # results = self._ivp_postprocess(sol)
        results = sol
        return results

    def modal(self):
        pass

    def newmark(self, t0, tf, dt, max_iter=50, atol=1e-8):
        """
        Integrateur temporel implicite de Newmark-Newton.

        Schema trapeze (γ=0.5, β=0.25), inconditionnellement stable.
        A chaque pas de temps, les iterations de Newton convergent grace
        aux jacobiennes analytiques K = ∂B/∂q et E = ∂B/∂dq.

        Algorithme (cas general avec contraintes) :

          Prediction :
            d2q_{n+1} = 0
            dq_{n+1}  = dq_n + dt·(1 − γ)·d2q_n
            q_{n+1}   = q_n  + dt·dq_n + dt²·(0.5 − β)·d2q_n

          Iterations de Newton (indice k) :
            R_k   = [ A·d2q_k + Cᵀ·λ_k − B(q_k, dq_k) ]
                    [ C·d2q_k − D(q_k, dq_k)            ]

            K_eff = [ β̄·A − K − γ̄·E + ∂(Cᵀλ)/∂q ,  Cᵀ              ]
                    [ C_q + β̄·C − D_q − γ̄·D_dq    ,  0               ]

            Δx = −K_eff⁻¹·R_k

            q_{k+1}   = q_k   + Δx[:n_q]
            dq_{k+1}  = dq_k  + γ̄·Δx[:n_q]
            d2q_{k+1} = d2q_k + β̄·Δx[:n_q]
            λ_{k+1}   = λ_k   + Δx[n_q:]

          (cas sans contrainte : n_c = 0, blocs contraintes absents)

        Parameters
        ----------
        t0       : float   Temps initial.
        tf       : float   Temps final.
        dt       : float   Pas de temps.
        max_iter : int     Nombre maximum d'iterations Newton par pas.
        atol     : float   Tolerance sur le residu ||R|| pour convergence.

        Returns
        -------
        results : Result   Objet contenant q, dq, d2q pour chaque solide.
        """
        # --- Initialisation --------------------------------------------------
        self.build()
        t = np.arange(t0, tf, dt)
        n_t = len(t)
        n_q = self.info.n_q
        n_c = self.info.n_c

        gamma, beta, gamma_bar, beta_bar = self.param.newmark.update(dt)
        # Stockage des coefficients pour _newmark_residual
        self._newmark_gamma_bar = gamma_bar
        self._newmark_beta_bar = beta_bar

        ind_q = self._matrices.ind_q
        ind_dq = self._matrices.ind_dq

        # Stockage des resultats
        q_arr = np.zeros((n_q, n_t))
        dq_arr = np.zeros((n_q, n_t))
        d2q_arr = np.zeros((n_q, n_t))

        # Multiplicateurs de Lagrange courants (partagés avec _newmark_residual)
        self._newmark_lambda = np.zeros(n_c)

        # Conditions initiales
        y0 = self._matrices.y0
        q_arr[:, 0] = y0[ind_q]
        dq_arr[:, 0] = y0[ind_dq]
        d2q_arr[:, 0] = self._newmark_d2q0(t0, q_arr[:, 0], dq_arr[:, 0])

        # --- Boucle temporelle -----------------------------------------------
        for ind in range(1, n_t):
            t_n1 = t[ind]
            q_n = q_arr[:, ind - 1]
            dq_n = dq_arr[:, ind - 1]
            d2q_n = d2q_arr[:, ind - 1]

            # --- Prediction ---------------------------------------

            q_k = q_n + dt * dq_n + dt**2 * (0.5 - beta) * d2q_n
            dq_k = dq_n + dt * (1.0 - gamma) * d2q_n
            d2q_k = np.zeros(n_q)

            # --- Boucle Newton ------------------------------------------------
            norm_R = atol + 1.0
            jnd = 0
            while jnd < max_iter and norm_R > atol:

                # Evaluation du residu : r = A·q̈ − B + Cᵀ·λ  (et C·q̈ − D)
                R, K_eff = self._newmark_residual(t_n1, q_k, dq_k, d2q_k)

                # Critere de convergence relatif : ||r|| < ε·||f||
                # f designe ici les forces generalisees (norme de B)
                norm_R = np.linalg.norm(R)

                if norm_R <= atol:
                    break

                # --- Preconditionnement diagonal (deux niveaux) ---------------
                # Niveau 1 : normalisation par la racine des diagonales
                diag_K = np.diag(K_eff)
                diag_K = diag_K + (diag_K == 0)   # evite la division par zero
                Dl = np.diag(1.0 / np.sqrt(np.abs(diag_K)))
                K_pre = Dl @ K_eff @ Dl

                # Niveau 2 : normalisation par le max de chaque colonne
                col_max = np.array([1.0 / max(np.max(np.abs(K_pre[:, j])), 1e-14)
                                    for j in range(K_pre.shape[0])])
                P = np.diag(col_max)
                K_cond = P @ K_pre @ P

                # Resolution : S(q_{n+1})·Δq = −r_{n+1}
                delta_q_full = -P @ Dl @ np.linalg.solve(
                    K_cond, Dl @ P @ R)

                delta_q = delta_q_full[:n_q]

                # --- Correction -----------------------------------
                # q_{n+1}  += Δq
                # q̇_{n+1}  += γ̄·Δq     avec γ̄ = γ/(β·h)
                # q̈_{n+1}  += β̄·Δq     avec β̄ = 1/(β·h²)
                q_k += delta_q
                dq_k += gamma_bar * delta_q
                d2q_k += beta_bar * delta_q
                self._newmark_lambda += delta_q_full[n_q:]

                jnd += 1

            if norm_R >= atol:
                print(f"\n  Avertissement : pas t={t_n1:.4f}s non converge"
                      f" apres {jnd} iterations (|R|={norm_R:.2e})")

            q_arr[:, ind] = q_k
            dq_arr[:, ind] = dq_k
            d2q_arr[:, ind] = d2q_k

            print(f"\r  Progression : {t0:.2f}s < {t_n1:.3f}s < {tf:.2f}s"
                  f"  |  Newton = {jnd} iter  |  |R| = {norm_R:.2e}",
                  end="", flush=True)

        print()
        return self._newmark_postprocess(t, q_arr, dq_arr, d2q_arr)

    def _newmark_d2q0(self, t0, q0, dq0):
        """
        Acceleration initiale par resolution de A·d2q_0 = B(q_0, dq_0).
        Appele une seule fois au debut de newmark().
        """
        mat = self._matrices.copy()
        n_q = self.info.n_q
        y = np.zeros(2 * n_q)
        y[self._matrices.ind_q] = q0
        y[self._matrices.ind_dq] = dq0
        for i in self.interactions.values():
            mat = i.fun(t0, y, mat)
        # Systeme sans contraintes (n_c=0) ou avec (bloc superieur seulement)
        A = mat.A
        B = mat.B
        if self.info.n_c == 0:
            return np.linalg.solve(A, B)
        C = mat.C
        D = mat.D
        sys = np.block([[A, C.T], [C, mat.ZerC]])
        rhs = np.concatenate([B, D])
        return np.linalg.solve(sys, rhs)[:self.info.n_q]

    @abstractmethod
    def _newmark_residual(self, t, q, dq, d2q):
        """
        Residuel et jacobienne effective pour une iteration de Newton.

        Doit etre implemente dans chaque sous-classe concrete.

        Parametres
        ----------
        t    : float         Temps courant.
        q    : (n_q,)        Positions courantes.
        dq   : (n_q,)        Vitesses courantes.
        d2q  : (n_q,)        Accelerations courantes.

        Retourne
        --------
        R     : (n_q,)       Residu  R = A·d2q − B(q, dq)
        K_eff : (n_q, n_q)   Jacobienne effective
                             K_eff = β̄·A − K(q,dq) − γ̄·E(q,dq)
        """
        pass

    def _newmark_postprocess(self, t, q, dq, d2q):
        """
        Construit un objet Result a partir des tableaux Newmark.
        Compatible avec animate(), plot_trajectory(), plot_position().
        """
        r = self._extract_sol_int(self._result_container())
        r.n_t = len(t)
        r.t = t
        for nom_s, s in self.solids.items():
            r.q[nom_s] = q[s.ind_q, :]
            r.dq[nom_s] = dq[s.ind_q, :]
            r.d2q[nom_s] = d2q[s.ind_q, :]
        return r

    @abstractmethod
    def _result_container(self):
        pass

    def _ivp_postprocess(self, sol):
        # Indices of positions and velocities
        ind_q = self._matrices.ind_q
        ind_dq = self._matrices.ind_dq

        # Time, Positions and velocities
        t = sol.t
        y = sol.y
        q = y[ind_q, :]
        dq = y[ind_dq, :]

        # Accelerations
        d2q = np.zeros(q.shape)
        # For each time step
        for ind_t in range(len(t)):
            # Acceleration computation
            dy = self._odefun(t[ind_t], y[:, ind_t])
            d2q[:, ind_t] = dy[ind_dq]

        # Data storage
        r = self._extract_sol_int(self._result_container())
        r.n_t = len(t)
        r.t = t
        # Data sorting in solids
        for nom_s in list(self.solids.keys()):
            s = self.solids[nom_s]
            ind_q = s.ind_q
            ind_dq = s.ind_dq
            r.q[nom_s] = q[ind_q, :]
            r.dq[nom_s] = dq[ind_q, :]
            r.d2q[nom_s] = d2q[ind_q, :]
        return r

    def _extract_sol_int(self, obj):
        # Copy of the solids dictionary
        s = dict()
        for k, v in self.solids.items():
            s[k] = v.copy()
        # Copy of the interactions dictionary
        i = dict()
        for k, v in self.interactions.items():
            i[k] = v.copy()
        # Adding solids and interactions dictionaries to the object
        obj.solids = s
        obj.interactions = i
        return obj

    def animate_time(self):
        pass

    def __repr__(self):
        s = "class {} in {}\n".format(
            self.__class__.__name__, self.__class__.__module__)
        # s += "at {}\n".format(hex(id(self)))
        s += ".param \t\t = {}\n".format(self.param.__class__.__name__)
        s += ".info \t\t = {}\n".format(self.info.__class__.__name__)
        s += "._matrices \t = {}\n".format(self._matrices.__class__.__name__)
        s += ".is_built \t = {}\n".format(self.is_built)
        s += ".solids{}\n".format(list(self.solids.keys()))
        s += ".interactions{}".format(list(self.interactions.keys()))
        return s

    def _properties(self):
        s = self.__repr__()
        for i, f in self.solids.items():
            s += "\n\n.solids['{}']\n\t".format(i)
            s += f._properties().replace("\n", "\n\t")
        for i, f in self.interactions.items():
            s += "\n\n.interactions['{}']\n\t".format(i)
            s += f._properties().replace("\n", "\n\t")
        return s

    def properties(self):
        print(self._properties())

    def methods(self):
        s = "\n.add_solid(tag_S, label, m, iy, G_t0, Xs)\n"
        s += ".add_interaction(type, tag_I, label, **kwargs)\n"
        s += ".draw()\n"
        s += ".build()\n"
        s += ".ivp_solve(t0, tf, dt, method)\n"
        s += ".ivp_postprocess()\n"
        s += ".animate_time()\n"
        s += ".properties()\n"
        s += ".methods()\n"
        print(s)
