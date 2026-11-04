from .object_library import Vertex
from . import particles as P
from . import couplings as C
from . import lorentz as L
V_1 = Vertex(name='V_1', particles=[P.e__plus__, P.e__minus__, P.a], color=['1'], lorentz=[L.FFV1], couplings={(0,0): C.GC_A})
V_2 = Vertex(name='V_2', particles=[P.e__plus__, P.e__minus__, P.ap], color=['1'], lorentz=[L.FFV1], couplings={(0,0): C.GC_AP})
