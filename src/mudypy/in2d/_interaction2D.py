# -*- coding: utf-8 -*-
"""
Created on Mon Dec 18 15:27:14 2023

@author: renaudf
"""

from ._interactions2D.__init__ import Interaction
from ._interactions2D._Bushing import Bushing_1sFix
from ._interactions2D._HingeJoint import HingeJoint_1sFix, HingeJoint_2s
from ._interactions2D._SpringDashpot import SpringDashpot_1sFix, SpringDashpot_2s
# from abc import ABC, abstractmethod

# import numpy as np

# I_theta_theta = np.zeros((3, 3))
# I_theta_theta[2, 2] = 1


# class Interaction(ABC):
#     def __init__(self):
#         self.label  = ""     # Label of the interaction
#         self.n_c    = 0      # Number of contraints equations
#         self.n_sv   = 0      # Number of internal state variables
#         self.const_law = []  # Consitutive law
#         self.tag_S  = []     # Tags of the solids in interaction
#         self.tag_F  = []     # Tags of the frames in interaction

#     @abstractmethod
#     def _build(self, solids, param):
#         pass

#     @abstractmethod
#     def fun(self, t, y, matrices):
#         pass

#     @abstractmethod
#     def fun_post(self):
#         pass

#     @abstractmethod
#     def jac(self):
#         pass

#     @abstractmethod
#     def draw(self):
#         pass

#     @abstractmethod
#     def copy(self):
#         pass

#     def _copy(self, i):
#         self.label  = i.label
#         self.n_c    = i.n_c
#         self.n_sv   = i.n_sv
#         return i

#     def __repr__(self):
#         s  = "class {} in {}\n".format(self.__class__.__name__, self.__class__.__module__)
#         # s += "at {}\n".format(hex(id(self)))
#         s += ".label \t = {}\n".format(self.label)
#         s += ".n_c \t = {} constraints\n".format(self.n_c)
#         s += ".n_sv \t = {} state variables\n".format(self.n_sv)
#         s += ".tag_S \t = {}\n".format(self.tag_S)
#         s += ".tag_F \t = {}\n".format(self.tag_F)
#         return s

#     def _properties(self):
#         s = self.__repr__()
#         return s

#     def properties(self):
#         print(self._properties())

#     def methods(self):
#         s  = "\n.fun() gives dy/dt = f(t,y) for time integration\n"
#         s += ".fun_post() for results post-processing after time integration\n"
#         s += ".jac() for eigenvalue computation, Kalman and time integration\n"
#         s += ".draw() for graphical representation and animation\n"
#         s += ".properties()\n"
#         s += ".methods()\n"
#         print(s)


# ### List of available interactions


def interaction_factory(kind, **kwargs):
    if kind == "HingeJoint_1sFix":
        return HingeJoint_1sFix(**kwargs)
    elif kind == "HingeJoint_2s":
        return HingeJoint_2s(**kwargs)
    elif kind == "Bushing_1sFix":
        return Bushing_1sFix(**kwargs)
    elif kind == "SpringDashpot_1sFix":
        return SpringDashpot_1sFix(**kwargs)
    elif kind == "SpringDashpot_2s":
        return SpringDashpot_2s(**kwargs)
