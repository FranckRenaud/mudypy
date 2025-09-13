# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F. Renaud
"""

import numpy as np


class Struct:
    """Struct class allow to store any property."""

    pass


class Matrices:
    """Matrices class allow to store any Numpy array."""

    def copy(self):
        """Return a deep copy of the Matrices instance."""
        new = Matrices()
        for attribute, value in self.__dict__.items():
            setattr(new, attribute, value.copy())
        return new


class Param_Baumgarte:
    """Param_Baumgarte class allow to manage Baumgarte's parameters."""

    def __init__(self):
        self.xi = 1
        self.w0 = 2 * np.pi * 10
        self._2xiw0 = 0
        self._w02   = 0

    def build(self):
        """Compute intermediate variables 2*xi*w0 and w0**2."""
        self._2xiw0 = 2 * self.xi * self.w0
        self._w02   = self.w0**2

    def __repr__(self):
        """Return a printable representation of the class instance."""
        # s  = "class {} in {}\n".format(self.__class__.__name__, self.__class__.__module__)
        s  = ""
        s += ".xi \t = {}\n".format(self.xi)
        s += ".w0 \t = {}".format(self.w0)
        return s


class Param_Newmark:
    """Param_Newmark class allow to manage Newmark's parameters."""

    def __init__(self):
        self.gamma  = 0.5
        self.beta   = 0.25
        self._gamma = 0
        self._beta  = 0

    def build(self, dt=1):
        """
        Compute intermediate variables depending on the time step dt.

            * _gamma_t = gamma / (beta * dt)
            * _beta_t = 1 / (beta * dt^2)
        """
        self._gamma_t   = self.gamma / (self.beta * dt)
        self._beta_t    = 1 / (self.beta * dt**2)

    def __repr__(self):
        """Return a printable representation of the class instance."""
        # s  = "class {} in {}\n".format(self.__class__.__name__, self.__class__.__module__)
        s  = ""
        s += ".gamma \t = {}\n".format(self.gamma)
        s += ".beta \t = {}\n".format(self.beta)
        s += "._gamma  = {}\n".format(self._gamma)
        s += "._beta \t = {}".format(self._beta)
        return s


class Param:
    """
    Param class allow to manage parameters.

    Among them:

        + the gravity constant
        + Baumgarte's parameters
        + Newmark's parameters.
    """

    def __init__(self):
        self.g = 9.81
        # Baumegarte parameters
        self.bmgt = Param_Baumgarte()
        # Newmark parameters
        self.newmark = Param_Newmark()

    def build(self):
        """Compute Newmark and Baumgarte's intermediate variables."""
        self.bmgt.build()
        self.newmark.build()

    def __repr__(self):
        """Return a printable representation of the class instance."""
        s  = "class {} in {}\n".format(
            self.__class__.__name__, self.__class__.__module__)
        s += ".g \t\t = {}\n".format(self.g)
        s += self.bmgt.__repr__()
        s += "\n"
        s += self.newmark.__repr__()
        return s
