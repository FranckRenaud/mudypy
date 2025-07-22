# __all__ = ["multibody2D"]
from abc import ABC, abstractmethod
import numpy as np

I_theta_theta = np.zeros((3, 3))
I_theta_theta[2, 2] = 1


class Interaction(ABC):
    def __init__(self):
        self.label  = ""     # Label of the interaction
        self.n_c    = 0      # Number of contraints equations
        self.n_sv   = 0      # Number of internal state variables
        self.const_law = []  # Consitutive law
        self.tag_S  = []     # Tags of the solids in interaction
        self.tag_F  = []     # Tags of the frames in interaction

    @abstractmethod
    def _build(self, solids, param):
        pass

    @abstractmethod
    def fun(self, t, y, matrices):
        pass

    @abstractmethod
    def fun_post(self):
        pass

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
        self.label  = i.label
        self.n_c    = i.n_c
        self.n_sv   = i.n_sv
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


print(__spec__.loader.name)
