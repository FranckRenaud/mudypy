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
            if hasattr(value, 'copy'):   # numpy arrays
                setattr(new, attribute, value.copy())
            else:                        # float, int, bool, None, ...
                setattr(new, attribute, value)
        return new


class Param_Baumgarte:
    """Param_Baumgarte class allow to manage Baumgarte's parameters."""

    def __init__(self):
        self.xi = 1
        self.w0 = 2 * np.pi * 10
        self._2xiw0 = 0
        self._w02 = 0

    def build(self):
        """Compute intermediate variables 2*xi*w0 and w0**2."""
        self._2xiw0 = 2 * self.xi * self.w0
        self._w02 = self.w0**2

    def __repr__(self):
        """Return a printable representation of the class instance."""
        # s  = "class {} in {}\n".format(self.__class__.__name__, self.__class__.__module__)
        s = ""
        s += ".xi \t = {}\n".format(self.xi)
        s += ".w0 \t = {}".format(self.w0)
        return s


class Param_Newmark:
    """
    Parametres de la methode de Newmark.

    Attributs publics :
        gamma  : parametre gamma  (defaut 0.5 — schema trapeze)
        beta   : parametre beta   (defaut 0.25 — schema trapeze)

    La methode update(dt) calcule et retourne les coefficients derives :
        gamma_bar = gamma / (beta * dt)      [s^{-1}]
        beta_bar  = 1 / (beta * dt^2)        [s^{-2}]
    """

    def __init__(self):
        self.gamma = 0.5
        self.beta = 0.25

    def update(self, dt):
        """
        Calcule les coefficients derives pour un pas de temps dt.

        Retourne
        --------
        gamma     : float
        beta      : float
        gamma_bar : float  =  gamma / (beta * dt)
        beta_bar  : float  =  1 / (beta * dt^2)
        """
        gamma_bar = self.gamma / (self.beta * dt)
        beta_bar = 1.0 / (self.beta * dt**2)
        return self.gamma, self.beta, gamma_bar, beta_bar

    def __repr__(self):
        """Return a printable representation of the class instance."""
        s = ""
        s += ".gamma = {}\n".format(self.gamma)
        s += ".beta  = {}".format(self.beta)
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
        """Compute Baumgarte's intermediate variables."""
        self.bmgt.build()

    def __repr__(self):
        """Return a printable representation of the class instance."""
        s = "class {} in {}\n".format(
            self.__class__.__name__, self.__class__.__module__)
        s += ".g \t\t = {}\n".format(self.g)
        s += self.bmgt.__repr__()
        s += "\n"
        s += self.newmark.__repr__()
        return s
