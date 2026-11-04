from .object_library import Vertex
from . import particles as P
from . import couplings as C
from . import lorentz as L
V_1 = Vertex(name='V_1', particles=[P.e__plus__, P.N, P.W__minus__], color=['1'], lorentz=[L.FFV_L], couplings={(0,0): C.GC_HNL})
V_2 = Vertex(name='V_2', particles=[P.N, P.e__minus__, P.W__plus__], color=['1'], lorentz=[L.FFV_L], couplings={(0,0): C.GC_HNL_CC})
