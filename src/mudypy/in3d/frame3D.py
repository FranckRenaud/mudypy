# -*- coding: utf-8 -*-
"""
Created on Sat Sep 13 22:01:46 2025

@author: renaudf
"""

import numpy as np
from ..frame import Frame as _Frame
from .utils3D import zer3, q_id


class Frame(_Frame):
    def __init__(self, label="frame", P=zer3, p=q_id):
        super().__init__()
        self.label = label
        self.position = P
        self.p = p

    def copy(self):
        label   = self.label
        P       = np.copy(self.position)
        p   = self.p
        f = Frame(label=label, P=P, p=p)
        return f

    def __repr__(self):
        s  = "class {} in {}\n".format(
            self.__class__.__name__, self.__class__.__module__)
        # s += "at {}\n".format(hex(id(self)))
        # s += ".label \t\t = {}\n".format(self.label)
        s += ".position \t = [{:.2f}, {:.2f}, {:.2f}] m\n".format(*self.position)
        s += ".p \t\t\t = [{:.2f}, {:.2f}, {:.2f}, {:.2f}]".format(*self.p)
        return s
