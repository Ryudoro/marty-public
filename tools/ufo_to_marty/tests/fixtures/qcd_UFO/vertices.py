from .object_library import Vertex
from . import particles as P
from . import couplings as C
from . import lorentz as L
V_QCD = Vertex(name='V_QCD', particles=[P.q__tilde__, P.q, P.g], color=['T(3,2,1)'], lorentz=[L.FFV1], couplings={(0,0): C.GC_QCD})
