# __all__ = ["multibody2D"]

from ._model2D import Model
from .._common import Struct, _Interaction
from ._solid2D import Frame, Solid
from ._interactions2D._HingeJoint import HingeJoint_1sFix

print(__spec__.loader.name)
