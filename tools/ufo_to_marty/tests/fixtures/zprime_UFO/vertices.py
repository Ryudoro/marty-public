from .object_library import Vertex
from . import particles as P
from . import couplings as C
from . import lorentz as L
V_1 = Vertex(name='V_1', particles=[P.mu__plus__, P.mu__minus__, P.zprime], color=['1'], lorentz=[L.FFV_L, L.FFV_R], couplings={(0,0): C.GC_L, (0,1): C.GC_R})
