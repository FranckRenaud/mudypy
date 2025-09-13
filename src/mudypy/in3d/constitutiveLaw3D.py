# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F.RENAUD
"""

from abc import ABC, abstractmethod

class ConstitutiveLaw(ABC):
    @abstractmethod
    def force(self, x, dx):
        pass

    @abstractmethod
    def moment(self, a, da ):
        pass

