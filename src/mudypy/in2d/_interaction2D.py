# -*- coding: utf-8 -*-
"""
Created on Mon Dec 18 15:27:14 2023

@author: renaudf
"""

from .._common import _Interaction
from ._interactions2D._Bushing import Bushing_1sFix
from ._interactions2D._HingeJoint import HingeJoint_1sFix, HingeJoint_2s
from ._interactions2D._SpringDashpot import SpringDashpot_1sFix, SpringDashpot_2s


# List of available interactions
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
