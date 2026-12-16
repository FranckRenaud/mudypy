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
        """Class for models."""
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
    def solid_add(self):
        pass

    @abstractmethod
    def frame_add(self):
        pass

    @abstractmethod
    def interaction_add(self, kind, tag_I="interaction", label="interaction", **kwargs):
        pass

    def copy(self):
        """Abstract method : create a deep copy of the instance."""
        m = Model()
        for k, v in self.solids.items():
            m.solids[k] = v.copy()
        for k, v in self.interactions.items():
            m.interactions[k] = v.copy()

    def visual_get(self):
        """Get the data for visualisation."""
        liste = [val.visual_get() for val in self.solids]
        liste.extend([val.visual_get() for val in self.interactions])
        return liste

    def visualize(self):
        """Visualize the model."""
        pass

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

        # ── Matrices du DAE ───────────────────────────────────────────────────
        self._matrices.C = np.zeros((n_c, n_q))
        self._matrices.C_q = np.zeros((n_c, n_q))
        self._matrices.D = np.zeros(n_c)
        self._matrices.D_q = np.zeros((n_c, n_q))
        self._matrices.D_dq = np.zeros((n_c, n_q))
        self._matrices.ZerC = np.zeros((n_c, n_c))

        # ── Jacobiennes ─────────
        self._matrices.K_soft = np.zeros((n_q, n_q))
        self._matrices.E_soft = np.zeros((n_q, n_q))
        self._matrices.Jc = np.zeros((n_q, n_q))

        # ── État Newton courant ───────────────────────────────────────────────
        self._matrices.lambda_c = np.zeros(n_c)   # multiplicateurs courants
        self._matrices.d2q_k = np.zeros(n_q)   # accélérations courantes

        # ── Paramètres Newmark (mis à jour dans newmark()) ────────────────────
        self._matrices.gamma_bar = 0.              # γ/(β·h)
        self._matrices.beta_bar = 0.              # 1/(β·h²)
        self._matrices.lambda0 = None            # injection λ statique

    def _build_initial_conditions(self):
        y0 = np.zeros(2 * self.info.n_q)
        for s in self.solids.values():
            y0[s.ind_q] = s.q_t0
            y0[s.ind_dq] = s.dq_t0
        self._matrices.y0 = y0

    @abstractmethod
    def _static_fun(self, y):
        pass

    @abstractmethod
    def _odefun(self, t, y):
        pass

    @abstractmethod
    def _odefun_jac(self, t, y):
        pass

    @abstractmethod
    def _odefun_post(self, t, y):
        pass

    def ivp_solve(self, t0, tf, dt, method='RK45', max_step=np.inf, rtol=1e-3, atol=1e-6, **kwarks):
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
                            max_step=max_step, rtol=rtol, atol=atol, **kwarks)

        # Results post-processing
        results = self._ivp_postprocess(sol)
        return results

    def static(self, step=1000, max_conv_step=np.inf, etol=1e-9):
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
        sol : array (n_q + n_c,)  vecteur [q_stat, lam_stat].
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
            print(
                f"\rProgression : {round((ind + 1) / step * 100, 1)}%", end="", flush=True)
        # Results post-processing
        # results = self._ivp_postprocess(sol)
        results = sol
        return results

    def modal(self):
        pass

    def newmark(self, t0, tf, dt, max_iter=np.inf, atol=1e-9,
                jac_update=1, lambda0=None, d2q0=None):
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
        t0 : float
            Time at the initial step.
        tf : float
            Time at the final step.
        dt : float
            Duration between time step.
        max_step : int, optional
            Maximum of iteration for the convergence process.
            The default is np.inf.
        atol : float, optional
            Absolute tolerencement for the convergence of the iteration.
            The default is 1e-6.

        Returns
        -------
        results : _Result
            Contain the state (position, velocity, acceleration and Lagrange
            multiplier) of the dynamic analysis.

        """
        # ---------------------------------------------------------------------
        # Initialization :
        # Updating of the model before time integration
        self.build()
        # Parameters for time integration
        t = np.arange(t0, tf, dt)
        # Definition of vectors and matrices length
        n_t = len(t)
        n_q = self.info.n_q
        n_s = self.info.n_s
        n_c = self.info.n_c
        # Initiation of parameter of Newmark
        gamma, beta, _gamma, _beta = self.param.newmark.update(dt)
        # Indexes for select position, velocity and all Lagrange multiplier
        ind_q = []
        ind_lamb = []
        for s in self.solids.values():
            ind_q.append(s.ind_q[:7])
            ind_lamb.append(s.ind_q[7])
        ind_q = np.concatenate(np.array(ind_q))
        ind_lamb = ind_lamb + [n_q + x for x in range(n_c)]
        ind_qL = ind_lamb[:n_s]
        ind_dq = ind_q + n_q
        # Initialization temporary variables
        y = self._matrices.y0.copy()
        dy = self._odefun(t0, y)
        delta_q = np.zeros(n_q)
        q_t = np.zeros((n_q))
        dq_t = np.zeros((n_q))
        d2q_t = np.zeros((n_q))
        lamb_t = np.zeros((n_c + n_s))
        # Initialization results
        q = np.zeros((n_q, n_t))
        dq = np.zeros((n_q, n_t))
        d2q = np.zeros((n_q, n_t))
        lamb = np.zeros((n_c + n_s, n_t))
        q[ind_q, 0] = y[ind_q].copy()
        dq[ind_q, 0] = y[ind_dq].copy()
        d2q[ind_q, 0] = dy[ind_dq].copy()
        # ---------------------------------------------------------------------
        # Time iteration :
        for ind in range(1, n_t):
            # Time initialization
            # State :
            q_t = q[:, ind - 1] + dt * dq[:, ind - 1] \
                + dt**2 * (0.5 - beta) * d2q[:, ind - 1]
            dq_t = dq[:, ind - 1] \
                + dt * (1 - gamma) * d2q[:, ind - 1]
            d2q_t *= 0
            lamb_t *= 0
            # Temporary variables :
            y[ind_q] = q_t[ind_q].copy()
            y[ind_dq] = dq_t[ind_q].copy()
            norm_corr = 1 + atol
            # Step iteration
            jnd = 0
            while (jnd < max_step) and (norm_corr > atol):
                jnd += 1
                # Compute the state update
                # reduce the conditionment matrix by introducing Dr and Dl
                # Dr_ and Dl_ are the invert matrix of Dr and Dl
                #   delta = - D^{-1}.r
                #   delta = - ( Dr_.Dr.D.Dl.Dl_ )^{-1}.r
                #   delta = - Dl( Dr.D.Dl )\Dr.r
                D, resi = self._newmark(t[ind], y, d2q_t, lamb_t[n_s:])
                pre_cond = np.linalg.inv(
                    np.power(np.diag(np.diag(D) + (np.diag(D) == 0)), 0.5))
                D_pre_cond = pre_cond @ D @ pre_cond
                P_ = np.diag(np.array(
                    [1 / np.max(np.abs(D_pre_cond[:, ind])) for ind in range(np.shape(D)[0])]))
                D_cond = P_ @ D_pre_cond @ P_
                delta = -0.7 * \
                    P_ @ pre_cond @ np.linalg.solve(D_cond,
                                                    pre_cond @ P_ @ resi)
                delta_q[ind_q] = delta[ind_q]
                # Update temporary data
                q_t = q_t.T + delta_q
                dq_t = dq_t.T + delta_q * _gamma
                d2q_t = d2q_t.T + delta_q * _beta
                lamb_t = lamb_t.T + delta[ind_lamb]
                # Compute the new residue
                y[ind_q] = q_t[ind_q].copy()
                y[ind_dq] = dq_t[ind_q].copy()
                d2q_t[ind_qL] = lamb_t[:n_s].copy()
                norm_corr = np.linalg.norm(np.linalg.inv(
                    P_ @ pre_cond) @ delta) / (n_q + n_c)
            print(
                f"\rProgression : {t0}s < {round(t[ind], 2)}s < {tf}s%", end="", flush=True)
            # Save result at time t
            q[:, ind] = q_t.copy()
            dq[:, ind] = dq_t.copy()
            d2q[:, ind] = d2q_t.copy()
            lamb[:, ind] = lamb_t.copy()
        # ---------------------------------------------------------------------
        # Results post-processing :
        sol = dict()
        sol['q'] = q
        sol['dq'] = dq
        sol['d2q'] = d2q
        sol['lamb'] = lamb
        # results = self._ivp_postprocess(sol)
        results = sol
        return results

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
