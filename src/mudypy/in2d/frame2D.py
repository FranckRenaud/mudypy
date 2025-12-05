# -*- coding: utf-8 -*-
"""
Created on Sat Sep 13 22:01:46 2025

@author: renaudf
"""

import numpy as np

from ..frame import Frame as _Frame
# from ..visualisation.visual_frame import VisualFrame
from .utils2D import zer2


class Frame(_Frame):
    def __init__(self, label="frame", P=zer2, theta=0):
        super().__init__()
        self.label = label
        self.position = P
        self.theta = theta
        # self.visu = VisualFrame()

    def copy(self):
        label   = self.label
        P       = np.copy(self.position)
        theta   = self.theta
        f = Frame(label=label, P=P, theta=theta)
        return f

    def visualize(self):
        P = np.zeros(3)
        P[[0,2]] = self.position
        c = np.cos(self.theta)
        s = np.sin(self.theta)
        R = np.array([[c, 0., s], [0., 1., 0.], [-s, 0., c]])
        self.visu.visualize(P, R)


    def __repr__(self):
        s  = "class {} in {}\n".format(self.__class__.__name__, self.__class__.__module__)
        # s += "at {}\n".format(hex(id(self)))
        s += ".label \t\t = {}\n".format(self.label)
        s += ".position \t = [{:.2f}, {:.2f}] m\n".format(*self.position)
        s += ".theta \t\t = {:.2f} rad".format(self.theta)
        return s
