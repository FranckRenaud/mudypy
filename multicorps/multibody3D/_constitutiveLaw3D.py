# -*- coding: utf-8 -*-
"""
Created on Mon Dec 18 15:32:44 2023

@author: renaudf
"""

from abc import ABC, abstractmethod

class ConstitutiveLaw(ABC):
    @abstractmethod
    def force(self, x, dx):
        pass

    @abstractmethod
    def moment(self, a, da ):
        pass

