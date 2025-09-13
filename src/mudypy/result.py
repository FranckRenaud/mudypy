# -*- coding: utf-8 -*-
"""
Created on Fri Jul 25 22:15:56 2025

@author: F. Renaud
"""

from abc import ABC, abstractmethod
import matplotlib.pyplot as plt


class Result(ABC):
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
        ax.xaxis.set_tick_params(labelsize=self.fts - 2)
        ax.yaxis.set_tick_params(labelsize=self.fts - 2)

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
        """Return a printable representation of the class instance."""
        s  = "class {} in {}\n".format(
            self.__class__.__name__, self.__class__.__module__)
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
