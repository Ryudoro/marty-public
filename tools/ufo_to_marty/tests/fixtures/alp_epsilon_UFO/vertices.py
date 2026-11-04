from .object_library import Vertex
from . import particles as P
from . import couplings as C
from . import lorentz as L
V_1 = Vertex(name='V_1', particles=[P.A1, P.A2, P.a], color=['1'], lorentz=[L.VVS_EPS], couplings={(0,0): C.GC_ALP})
