# -*- coding: utf-8 -*-
from .interactions2D.Bushing import Bushing_1sFix, Bushing_2s
from .interactions2D.HingeJoint import HingeJoint_1sFix, HingeJoint_2s
from .interactions2D.SpringDashpot import SpringDashpot_1sFix, SpringDashpot_2s
from .interactions2D.RollerJoint import RollerJoint_1sFix
from .interactions2D.ForceExt import ForceExterieure
from .interactions2D.Chargeroulante import ChargeRoulante


def interaction_factory(kind, **kwargs):
    if kind == "HingeJoint_1sFix":
        return HingeJoint_1sFix(**kwargs)
    elif kind == "HingeJoint_2s":
        return HingeJoint_2s(**kwargs)
    elif kind == "Bushing_1sFix":
        return Bushing_1sFix(**kwargs)
    elif kind == "Bushing_2s":
        return Bushing_2s(**kwargs)
    elif kind == "SpringDashpot_1sFix":
        return SpringDashpot_1sFix(**kwargs)
    elif kind == "SpringDashpot_2s":
        return SpringDashpot_2s(**kwargs)
    elif kind == "RollerJoint_1sFix":
        return RollerJoint_1sFix(**kwargs)
    elif kind == "ForceExt":
        return ForceExterieure(**kwargs)
    elif kind == "ChargeRoulante":
        return ChargeRoulante(**kwargs)
