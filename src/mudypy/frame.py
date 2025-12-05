# -*- coding: utf-8 -*-
"""
Created on Sat Sep 13 22:00:20 2025

@author: renaudf
"""

from abc import ABC, abstractmethod
from .visualisation.visual_frame import VisualFrame


class Frame(ABC):
    """Class for frames."""

    def __init__(self, label="frame", position=[]):
        self.label = label
        self.position = []
        self.visu = VisualFrame()

    @abstractmethod
    def copy(self):
        """Abstract method : create a deep copy of the instance."""
        pass

    @abstractmethod
    def visualize(self):
        """Abstract method : Visualize the frame."""
        pass

    def __repr__(self):
        """Return a string that describes the instance."""
        s  = "class {} in {}\n".format(self.__class__.__name__, self.__class__.__module__)
        # s += "at {}\n".format(hex(id(self)))
        s += ".label \t = {}".format(self.label)
        return s
