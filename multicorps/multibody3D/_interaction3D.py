# -*- coding: utf-8 -*-
"""
Created on Mon Dec 18 15:27:14 2023

@author: renaudf
"""

from abc import ABC, abstractmethod


class Interaction(ABC):
    def __init__(self):
        self.label     = ""     # Label of the interaction
        self.n_c       = 0      # Number of contraints equations
        self.n_sv      = 0      # Number of internal state variables
        self.const_law = []     # Consitutive law
        self.tag_S     = []     # Tags of the solids in interaction
        self.tag_F     = []     # Tags of the frames in interaction
        self.ind_q1    = []
        self.ind_dq1   = []

    @abstractmethod
    def _build(self, solids, param):
        pass

    @abstractmethod
    def fun(self, t, y, matrices):
        pass

    @abstractmethod
    def fun_post(self):
        pass
    
    """
    ###########################################################################
    ###########################################################################
    ###########################################################################
    
    
    ############################    SOLVE_IVP    ##############################
    Ici dy = f(t, y) où y = <q, dq>
    
    @abstractmethod
    def odefun(self, t, y, matrices):
        pass
    
    @abstractmethod
    def odefun_jac(self, t, y, matrices):
        pass
    
    @abstractmethod
    def odefun_post(self, t, y, matrices):
        pass
    
    #############################    NEWMARK    ###############################
    @abstractmethod
    def newmark_jac(self, t, q, dq, matrices):
        pass
    
    #############################    STATIC    ################################
    @abstractmethod
    def static_jac(self, t, q, dq, matrices):
        pass

    #############################    EIGENVALUE    ############################
    @abstractmethod
    def eigenvalue_jac(self, t, q, dq, matrices):
        pass

    ##############################    KALMAN    ###############################
    @abstractmethod
    def kalman_jac(self, t, q, dq, matrices):
        pass

    
    ###########################################################################
    ###########################################################################
    ###########################################################################
    """

    @abstractmethod
    def jac(self):
        pass

    @abstractmethod
    def draw(self):
        pass

    @abstractmethod
    def copy(self):
        pass

    def _copy(self, i):
        self.label   = i.label
        self.n_c     = i.n_c
        self.n_sv    = i.n_sv
        self.tag_S   = i.tag_S
        self.tag_F   = i.tag_F
        self.ind_q1  = i.ind_q1
        self.ind_dq1 = i.ind_dq1
        return i

    def __repr__(self):
        s  = "class {} in {}\n".format(self.__class__.__name__, self.__class__.__module__)
        # s += "at {}\n".format(hex(id(self)))
        s += ".label \t = {}\n".format(self.label)
        s += ".n_c \t = {} constraints\n".format(self.n_c)
        s += ".n_sv \t = {} state variables\n".format(self.n_sv)
        s += ".tag_S \t = {}\n".format(self.tag_S)
        s += ".tag_F \t = {}\n".format(self.tag_F)
        return s

    def _properties(self):
        s = self.__repr__()
        return s

    def properties(self):
        print(self._properties())

    def methods(self):
        s  = "\n.fun() gives dy/dt = f(t,y) for time integration\n"
        s += ".fun_post() for results post-processing after time integration\n"
        s += ".jac() for eigenvalue computation, Kalman and time integration\n"
        s += ".draw() for graphical representation and animation\n"
        s += ".properties()\n"
        s += ".methods()\n"
        print(s)


#### List of available interactions
from ._interactions3D._Spherical import Spherical_1sFix, Spherical_2s
from ._interactions3D._Bushing import Bushing_F_2s, Bushing_M_2s, Bushing_F_1sFix, Bushing_M_1sFix
from ._interactions3D._Equidistance import Equidistance_1sFix, Equidistance_2s
from ._interactions3D._Pivot import Pivot_1sFix, Pivot_2s
from ._interactions3D._Embedding import Embedding_1sFix, Embedding_2s


def interaction_factory(kind, **kwargs):
    if kind == "Spherical_1sFix":
        return Spherical_1sFix(**kwargs)
    elif kind == "Spherical_2s":
        return Spherical_2s(**kwargs)
    
    elif kind == "Bushing_F_2s":
        return Bushing_F_2s(**kwargs)
    elif kind == "Bushing_M_2s":
        return Bushing_M_2s(**kwargs)
    elif kind == "Bushing_F_1sFix":
        return Bushing_F_1sFix(**kwargs)
    elif kind == "Bushing_M_1sFix":
        return Bushing_M_1sFix(**kwargs)
    
    elif kind == "Equidistance_1sFix":
        return Equidistance_1sFix(**kwargs)
    elif kind == "Equidistance_2s":
        return Equidistance_2s(**kwargs)
    
    elif kind == "Pivot_1sFix":
        return Pivot_1sFix(**kwargs)
    elif kind == "Pivot_2s":
        return Pivot_2s(**kwargs)
    
    elif kind == "Embedding_1sFix":
        return Embedding_1sFix(**kwargs)
    elif kind == "Embedding_2s":
        return Embedding_2s(**kwargs)
