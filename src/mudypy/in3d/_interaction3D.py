# -*- coding: utf-8 -*-
"""
Created on Fri Dec 15 15:00:32 2023

@author: F.RENAUD and A.DEBARBOUILLE
"""

# List of available interactions
from ._interactions3D.Bushing import Bushing_F_2s, Bushing_M_2s, Bushing_F_1sFix, Bushing_M_1sFix
from ._interactions3D.BushingNL import BushingNL_F_2s, BushingNL_M_2s, BushingNL_F_1sFix, BushingNL_M_1sFix
from ._interactions3D.SpringDashpot import SpringDashpot_F_2s, SpringDashpot_F_1sFix, SpringDashpotNL_F_2s, SpringDashpotNL_F_1sFix
from ._interactions3D.Spherical import Spherical_1sFix, Spherical_2s
from ._interactions3D.Equidistance import Equidistance_1sFix, Equidistance_2s
from ._interactions3D.Hinge import Hinge_1sFix, Hinge_2s
from ._interactions3D.Slider import Slider_1sFix, Slider_2s
from ._interactions3D.Embedding import Embedding_1sFix, Embedding_2s
from ._interactions3D.Annular import Annular_1sFix, Annular_2s


def interaction_factory(kind, **kwargs):
    if kind == "Bushing_F_2s":
        return Bushing_F_2s(**kwargs)
    elif kind == "Bushing_M_2s":
        return Bushing_M_2s(**kwargs)
    elif kind == "Bushing_F_1sFix":
        return Bushing_F_1sFix(**kwargs)
    elif kind == "Bushing_M_1sFix":
        return Bushing_M_1sFix(**kwargs)
    elif kind == "SpringDashpot_F_2s":
        return SpringDashpot_F_2s(**kwargs)
    elif kind == "SpringDashpot_F_1sFix":
        return SpringDashpot_F_1sFix(**kwargs)

    elif kind == "BushingNL_F_2s":
        return BushingNL_F_2s(**kwargs)
    elif kind == "BushingNL_M_2s":
        return BushingNL_M_2s(**kwargs)
    elif kind == "BushingNL_F_1sFix":
        return BushingNL_F_1sFix(**kwargs)
    elif kind == "BushingNL_M_1sFix":
        return BushingNL_M_1sFix(**kwargs)
    elif kind == "SpringDashpotNL_F_2s":
        return SpringDashpotNL_F_2s(**kwargs)
    elif kind == "SpringDashpotNL_F_1sFix":
        return SpringDashpotNL_F_1sFix(**kwargs)

    elif kind == "Spherical_1sFix":
        return Spherical_1sFix(**kwargs)
    elif kind == "Spherical_2s":
        return Spherical_2s(**kwargs)

    elif kind == "Equidistance_1sFix":
        return Equidistance_1sFix(**kwargs)
    elif kind == "Equidistance_2s":
        return Equidistance_2s(**kwargs)

    elif kind == "Hinge_1sFix":
        return Hinge_1sFix(**kwargs)
    elif kind == "Hinge_2s":
        return Hinge_2s(**kwargs)

    elif kind == "Annular_1sFix":
        return Annular_1sFix(**kwargs)
    elif kind == "Annular_2s":
        return Annular_2s(**kwargs)

    elif kind == "Slider_1sFix":
        return Slider_1sFix(**kwargs)
    elif kind == "Slider_2s":
        return Slider_2s(**kwargs)

    elif kind == "Embedding_1sFix":
        return Embedding_1sFix(**kwargs)
    elif kind == "Embedding_2s":
        return Embedding_2s(**kwargs)
