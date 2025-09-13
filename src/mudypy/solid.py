# -*- coding: utf-8 -*-
"""
Created on Fri Jul 25 22:09:49 2025

@author: F. Renaud
"""

from abc import ABC, abstractmethod


class Solid(ABC):
    """Class for solids."""

    def __init__(self, label="solid"):
        self.label = label
        self.mass = []
        self.inertia = []

        self.q_t0 = []
        self.dq_t0 = []
        self.n_dof = 0
        self.frames = {"G": "Frame G"}
        self.ind_q = []
        self.ind_dq = []

    @abstractmethod
    def mass(self):
        """Abstract method : return the mass matrix of the solid."""
        pass

    @abstractmethod
    def weight(self, g):
        """Abstract method : return the weight vector of the solid."""
        pass

    @abstractmethod
    def add_frame(self, tag_F="frame", label="frame"):
        """Abstract method : add a frame to the solid."""
        self.frames[tag_F] = "Frame (label)"

    @abstractmethod
    def copy(self):
        """Abstract method : create a deep copy of the instance."""
        pass

    def __repr__(self):
        """Return a string that describes the instance."""
        s  = "class {} in {}\n".format(self.__class__.__name__, self.__class__.__module__)
        # s += "at {}\n".format(hex(id(self)))
        s += ".label \t = {}".format(self.label)
        return s

    def _properties(self):
        """Return a string listing the properties of the instance."""
        s = self.__repr__()
        for i, f in self.frames.items():
            s += "\n\n.frames['{}']\n\t".format( i )
            s += f.__repr__().replace("\n", "\n\t")
        return s

    def properties(self):
        """Display the properties of the instance."""
        print(self._properties())

    def methods(self):
        """Display the methods of the instance."""
        s  = "\n.mass()\n"
        s += ".weight(g)\n"
        s += ".add_frame(tag_F, label, ...)\n"
        s += ".properties()\n"
        s += ".methods()\n"
        print(s)
