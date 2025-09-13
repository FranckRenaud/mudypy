# -*- coding: utf-8 -*-
"""
Created on Sat Sep 13 22:00:20 2025

@author: renaudf
"""

from abc import ABC, abstractmethod


class Frame(ABC):
    def __init__(self, label="frame", position=[], orientation=[]):
        self.label = label
        self.position = position
        self.orientation = orientation

    @abstractmethod
    def copy(self):
        pass
