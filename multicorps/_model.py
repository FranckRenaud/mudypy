# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: renaudf
"""

from abc import ABC, abstractmethod

import numpy as np
import scipy.integrate as sci
import scipy.linalg as scl
import matplotlib.pyplot as plt


class Struct:
    pass


class Matrices:
    def copy(self):
        new = Matrices()
        for attribute, value in self.__dict__.items():
            setattr(new, attribute, value.copy())
        return new


class Param:
    def __init__(self):
        self.g = 9.81
        self.bmgt_xi = 1
        self.bmgt_w0 = 2 * np.pi * 10

    def __repr__(self):
        s  = "class {} in {}\n".format(self.__class__.__name__, self.__class__.__module__)
        s += ".g \t\t = {}\n".format(self.g)
        s += ".bmgt_xi \t = {}\n".format(self.bmgt_xi)
        s += ".bmgt_w0 \t = {}".format(self.bmgt_w0)
        return s


class _Model(ABC):
    def __init__(self):
        # Default parameters of the model
        self.param = Param()

        # Flag indicating whether the model is ready to run a calculation
        self.is_built = False

        # Empty dictionaries of solids
        self.solids = {}

        # Empty dictionaries of interactions
        self.interactions = {}

        # Some informations about the size of the model
        self.info = Struct()
        self.info.n_q = 0  # Number of position dofs = Length of vector q
        self.info.n_c = 0  # Number of constraints = Length of vector lambda

        # Some matrices for later computation
        self._matrices = Matrices()

    @abstractmethod
    def add_solid(self):
        pass

    @abstractmethod
    def add_frame(self):
        pass

    @abstractmethod
    def add_interaction(self, type, tag_I="interaction", label="interaction", **kwargs):
        pass

    def copy(self):
        m = _Model()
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
        
        if self.is_built != True:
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
            (M, F) = s.mass_weight(self.param.g)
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
        self._matrices.A        = scl.block_diag(*A)
        self._matrices.B        = np.concatenate(B)
        self._matrices.jac_q    = np.zeros((n_q, n_q))
        self._matrices.jac_dq   = np.zeros((n_q, n_q))
        self._matrices.y0       = np.zeros(2*n_q)
        self._matrices.y        = np.zeros(2*n_q)
        self._matrices.ind_q    = np.concatenate(ind_q)
        self._matrices.ind_dq   = n_q + self._matrices.ind_q

    def _build_interactions(self):
        # Number of interactions in the model
        self.info.n_i = len(self.interactions)
        self.info.n_c = 0  # Number of constraints = Length of vector lambda
        for i in self.interactions.values():
            i._build(self.solids, self.param)
            # Indices of the position constraints in matrix C
            i.ind_c = self.info.n_c + np.arange(0, i.n_c)
            # Updating of the total number of constraints
            self.info.n_c += i.n_c

        # Matrices A, B, C and D
        n_c = self.info.n_c
        n_q = self.info.n_q
        self._matrices.C        = np.zeros((n_c, n_q))
        self._matrices.D        = np.zeros(n_c)
        self._matrices.ZerC     = np.zeros((n_c, n_c))

    def _build_initial_conditions(self):
        y0 = np.zeros( 2 * self.info.n_q )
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
    
    def static(self, etol=1e-3, max_step=10):
        # Updating of the model before time integration
        self.build()
        
        # Convergence initialisation
        etat = 0
        delta_W = 2  # Work due to iterative state correction
        W_free = 1   # Work due to state correction when the external load is neglected
        iter = 0
        while delta_W > etol * W_free and iter < max_step:
            R, R_free, S = self._static_fun()
            R = np.hstack(R, R_free)
            delta = - linalg.solve(S, R)
            etat += delta
            (dq, dq_free) = delta
            delta_W = dq^t * R
            W_free = dq_free^t * R_free
            iter += 1
        pass

        
    def transient(self, t0, tf, dt, method='RK45', max_step=np.inf, rtol=1e-3, atol=1e-6):
        # Updating of the model before time integration
        self.build()

        # Parameters for time integration
        fun = self._odefun
        t_span = [t0, tf]
        y0 = self._matrices.y0
        t_eval = np.arange(t0, tf, dt)

        # Time integration itself
        sol = sci.solve_ivp(fun, t_span, y0, method=method, t_eval=t_eval, #vectorized=False,
                            max_step=max_step, rtol=rtol, atol=atol)

        # Results post-processing
        results = self._ivp_postprocess(sol)

        return results
    
    def modal(self):
        pass

    def kalman(self):
        pass

    @abstractmethod
    def _result_container(self):
        pass

    def _ivp_postprocess(self, sol):
        # Indices of positions and velocities
        ind_q  = self._matrices.ind_q
        ind_dq = self._matrices.ind_dq

        # Time, Positions and velocities
        t   = sol.t
        y   = sol.y
        q   = y[ind_q, :]
        dq  = y[ind_dq, :]

        # Accelerations
        d2q = np.zeros(q.shape)
        # For each time step
        for ind_t in range(len(t)):
            # Acceleration computation
            dy = self._odefun(t[ind_t], y[:, ind_t])
            d2q[:, ind_t] = dy[ind_dq]

        # Data storage
        r = self._extract_sol_int( self._result_container() )
        r.n_t = len(t)
        r.t = t
        # Data sorting in solids
        for nom_s in list(self.solids.keys()):
            s = self.solids[nom_s]
            ind_q  = s.ind_q
            ind_dq = s.ind_dq
            r.q[nom_s]   =   q[ind_q, :]
            r.dq[nom_s]  =  dq[ind_q, :]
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
        s  = "class {} in {}\n".format(self.__class__.__name__, self.__class__.__module__)
        # s += "at {}\n".format(hex(id(self)))
        s += ".param \t\t = {}\n".format(self.param.__class__.__name__)
        s += ".info \t\t = {}\n".format(self.info.__class__.__name__)
        s += "._matrices \t = {}\n".format(self._matrices.__class__.__name__)
        s += ".is_built \t = {}\n".format(self.is_built)
        s += ".solids{}\n".format( list(self.solids.keys()) )
        s += ".interactions{}".format( list(self.interactions.keys()) )
        return s

    def _properties(self):
        s = self.__repr__()
        for i, f in self.solids.items():
            s += "\n\n.solids['{}']\n\t".format( i )
            s += f._properties().replace("\n", "\n\t")
        for i, f in self.interactions.items():
            s += "\n\n.interactions['{}']\n\t".format( i )
            s += f._properties().replace("\n", "\n\t")
        return s

    def properties(self):
        print(self._properties())

    def methods(self):
        s  = "\n.add_solid(tag_S, label, m, iy, G_t0, Xs)\n"
        s += ".add_interaction(type, tag_I, label, **kwargs)\n"
        s += ".draw()\n"
        s += ".build()\n"
        s += ".ivp_solve(t0, tf, dt, method)\n"
        s += ".ivp_postprocess()\n"
        s += ".animate_time()\n"
        s += ".properties()\n"
        s += ".methods()\n"
        print(s)


class _Result_static(ABC):
    def __init__(self):
        self.label = "Model 1"
        self.solids = dict()
        self.interactions = dict()
        self.n_t = 1
        self.t   = 0
        self.q   = dict()
        self.dq  = dict()
        self.d2q = dict()
        self.fts = 16
        pass

    @abstractmethod
    def position_R0(self):
        pass

    @abstractmethod
    def velocity_R0(self):
        pass

    @abstractmethod
    def acceleration_R0(self):
        pass

    @abstractmethod
    def base_change(self):
        pass

    @abstractmethod
    def plot_position(self):
        pass

    @abstractmethod
    def plot_trajectory(self):
        pass

    def _figure(self, ax):
        ax.xaxis.label.set_fontsize(self.fts)
        ax.yaxis.label.set_fontsize(self.fts)
        ax.title.set_fontsize(self.fts)
        ax.xaxis.set_tick_params(labelsize=self.fts-2)
        ax.yaxis.set_tick_params(labelsize=self.fts-2)

    @abstractmethod
    def figure_0_trajectory(self, fig_title='Trajectory', title=''):
        pass

    def __repr__(self):
        s  = "class {} in {}\n".format(self.__class__.__name__, self.__class__.__module__)
        # s += "at {}\n".format(hex(id(self)))
        s += ".solids{}\n".format( list(self.solids.keys()) )
        s += ".interactions{}\n".format( list(self.interactions.keys()) )
        s += ".q{}\n".format( list(self.q.keys()) )
        s += ".dq{}\n".format( list(self.dq.keys()) )
        s += ".d2q{}\n".format( list(self.d2q.keys()) )
        return s

    def _properties(self):
        s = self.__repr__()
        for i, f in self.solids.items():
            s += "\n\n.solids['{}']\n\t".format( i )
            s += f._properties().replace("\n", "\n\t")
        for i, f in self.interactions.items():
            s += "\n\n.interactions['{}']\n\t".format( i )
            s += f._properties().replace("\n", "\n\t")
        return s

    def properties(self):
        print(self._properties())

    def methods(self):
        s  = "\n.add_solid(tag_S, label, m, iy, G_t0, Xs)\n"
        s += ".figure_position(self, fig_title='Position', title='')\n"
        print(s)



class _Result_transient(ABC):
    def __init__(self):
        self.label = "Model 1"
        self.solids = dict()
        self.interactions = dict()
        self.n_t = 1
        self.t   = 0
        self.q   = dict()
        self.dq  = dict()
        self.d2q = dict()
        self.fts = 16
        pass

    @abstractmethod
    def position_R0(self):
        pass

    @abstractmethod
    def velocity_R0(self):
        pass

    @abstractmethod
    def acceleration_R0(self):
        pass

    @abstractmethod
    def base_change(self):
        pass

    @abstractmethod
    def plot_position(self):
        pass

    @abstractmethod
    def plot_trajectory(self):
        pass

    def _figure(self, ax):
        ax.xaxis.label.set_fontsize(self.fts)
        ax.yaxis.label.set_fontsize(self.fts)
        ax.title.set_fontsize(self.fts)
        ax.xaxis.set_tick_params(labelsize=self.fts-2)
        ax.yaxis.set_tick_params(labelsize=self.fts-2)

    @abstractmethod
    def figure_0_trajectory(self, fig_title='Trajectory', title=''):
        pass

    def figure_0_position(self, fig_title='Position', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Position [m]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def figure_0_angle(self, fig_title='Angle', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Angle [rad]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def figure_1_velocity(self, fig_title='Velocity', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Velocity [m/s]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def figure_1_angular_velocity(self, fig_title='Angular velocity', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Angular velocity [rad/s]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def figure_2_acceleration(self, fig_title='Acceleration', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Acceleration [m/s$^2$]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def figure_2_angular_acceleration(self, fig_title='Angular acceleration', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Angular acceleration [rad/s$^2$]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def __repr__(self):
        s  = "class {} in {}\n".format(self.__class__.__name__, self.__class__.__module__)
        # s += "at {}\n".format(hex(id(self)))
        s += ".solids{}\n".format( list(self.solids.keys()) )
        s += ".interactions{}\n".format( list(self.interactions.keys()) )
        s += ".q{}\n".format( list(self.q.keys()) )
        s += ".dq{}\n".format( list(self.dq.keys()) )
        s += ".d2q{}\n".format( list(self.d2q.keys()) )
        return s

    def _properties(self):
        s = self.__repr__()
        for i, f in self.solids.items():
            s += "\n\n.solids['{}']\n\t".format( i )
            s += f._properties().replace("\n", "\n\t")
        for i, f in self.interactions.items():
            s += "\n\n.interactions['{}']\n\t".format( i )
            s += f._properties().replace("\n", "\n\t")
        return s

    def properties(self):
        print(self._properties())

    def methods(self):
        s  = "\n.add_solid(tag_S, label, m, iy, G_t0, Xs)\n"
        s += ".figure_position(self, fig_title='Position', title='')\n"
        print(s)



class _Result_modal(ABC):
    def __init__(self):
        self.label = "Model 1"
        self.solids = dict()
        self.interactions = dict()
        self.n_t = 1
        self.t   = 0
        self.q   = dict()
        self.dq  = dict()
        self.d2q = dict()
        self.fts = 16
        pass

    @abstractmethod
    def position_R0(self):
        pass

    @abstractmethod
    def velocity_R0(self):
        pass

    @abstractmethod
    def acceleration_R0(self):
        pass

    @abstractmethod
    def base_change(self):
        pass

    @abstractmethod
    def plot_position(self):
        pass

    @abstractmethod
    def plot_trajectory(self):
        pass

    def _figure(self, ax):
        ax.xaxis.label.set_fontsize(self.fts)
        ax.yaxis.label.set_fontsize(self.fts)
        ax.title.set_fontsize(self.fts)
        ax.xaxis.set_tick_params(labelsize=self.fts-2)
        ax.yaxis.set_tick_params(labelsize=self.fts-2)

    @abstractmethod
    def figure_0_trajectory(self, fig_title='Trajectory', title=''):
        pass

    def figure_0_position(self, fig_title='Position', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Position [m]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def figure_0_angle(self, fig_title='Angle', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Angle [rad]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def figure_1_velocity(self, fig_title='Velocity', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Velocity [m/s]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def figure_1_angular_velocity(self, fig_title='Angular velocity', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Angular velocity [rad/s]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def figure_2_acceleration(self, fig_title='Acceleration', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Acceleration [m/s$^2$]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def figure_2_angular_acceleration(self, fig_title='Angular acceleration', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Angular acceleration [rad/s$^2$]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def __repr__(self):
        s  = "class {} in {}\n".format(self.__class__.__name__, self.__class__.__module__)
        # s += "at {}\n".format(hex(id(self)))
        s += ".solids{}\n".format( list(self.solids.keys()) )
        s += ".interactions{}\n".format( list(self.interactions.keys()) )
        s += ".q{}\n".format( list(self.q.keys()) )
        s += ".dq{}\n".format( list(self.dq.keys()) )
        s += ".d2q{}\n".format( list(self.d2q.keys()) )
        return s

    def _properties(self):
        s = self.__repr__()
        for i, f in self.solids.items():
            s += "\n\n.solids['{}']\n\t".format( i )
            s += f._properties().replace("\n", "\n\t")
        for i, f in self.interactions.items():
            s += "\n\n.interactions['{}']\n\t".format( i )
            s += f._properties().replace("\n", "\n\t")
        return s

    def properties(self):
        print(self._properties())

    def methods(self):
        s  = "\n.add_solid(tag_S, label, m, iy, G_t0, Xs)\n"
        s += ".figure_position(self, fig_title='Position', title='')\n"
        print(s)



class _Result_kalman(ABC):
    def __init__(self):
        self.label = "Model 1"
        self.solids = dict()
        self.interactions = dict()
        self.n_t = 1
        self.t   = 0
        self.q   = dict()
        self.dq  = dict()
        self.d2q = dict()
        self.fts = 16
        pass

    @abstractmethod
    def position_R0(self):
        pass

    @abstractmethod
    def velocity_R0(self):
        pass

    @abstractmethod
    def acceleration_R0(self):
        pass

    @abstractmethod
    def base_change(self):
        pass

    @abstractmethod
    def plot_position(self):
        pass

    @abstractmethod
    def plot_trajectory(self):
        pass

    def _figure(self, ax):
        ax.xaxis.label.set_fontsize(self.fts)
        ax.yaxis.label.set_fontsize(self.fts)
        ax.title.set_fontsize(self.fts)
        ax.xaxis.set_tick_params(labelsize=self.fts-2)
        ax.yaxis.set_tick_params(labelsize=self.fts-2)

    @abstractmethod
    def figure_0_trajectory(self, fig_title='Trajectory', title=''):
        pass

    def figure_0_position(self, fig_title='Position', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Position [m]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def figure_0_angle(self, fig_title='Angle', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Angle [rad]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def figure_1_velocity(self, fig_title='Velocity', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Velocity [m/s]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def figure_1_angular_velocity(self, fig_title='Angular velocity', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Angular velocity [rad/s]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def figure_2_acceleration(self, fig_title='Acceleration', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Acceleration [m/s$^2$]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def figure_2_angular_acceleration(self, fig_title='Angular acceleration', title=''):
        fig = plt.figure(num=fig_title)
        ax = fig.subplots()
        ax.set_xlabel('Time [s]')
        ax.set_ylabel('Angular acceleration [rad/s$^2$]')
        ax.set_title(title)
        self._figure(ax)
        return fig, ax

    def __repr__(self):
        s  = "class {} in {}\n".format(self.__class__.__name__, self.__class__.__module__)
        # s += "at {}\n".format(hex(id(self)))
        s += ".solids{}\n".format( list(self.solids.keys()) )
        s += ".interactions{}\n".format( list(self.interactions.keys()) )
        s += ".q{}\n".format( list(self.q.keys()) )
        s += ".dq{}\n".format( list(self.dq.keys()) )
        s += ".d2q{}\n".format( list(self.d2q.keys()) )
        return s

    def _properties(self):
        s = self.__repr__()
        for i, f in self.solids.items():
            s += "\n\n.solids['{}']\n\t".format( i )
            s += f._properties().replace("\n", "\n\t")
        for i, f in self.interactions.items():
            s += "\n\n.interactions['{}']\n\t".format( i )
            s += f._properties().replace("\n", "\n\t")
        return s

    def properties(self):
        print(self._properties())

    def methods(self):
        s  = "\n.add_solid(tag_S, label, m, iy, G_t0, Xs)\n"
        s += ".figure_position(self, fig_title='Position', title='')\n"
        print(s)

