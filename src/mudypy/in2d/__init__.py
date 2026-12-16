# __all__ = ["multibody2D"]

from ..interaction import Interaction
from ..utils import Struct
from .model2D import Model
from .solid2D import Frame, Solid
from .interactions2D.HingeJoint import HingeJoint_1sFix
from .interactions2D.Bushing import Bushing_2s

print(__spec__.loader.name)
