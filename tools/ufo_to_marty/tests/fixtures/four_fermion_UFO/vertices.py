from .object_library import Vertex
from . import particles as P
from . import couplings as C
from . import lorentz as L
V_1 = Vertex(name='V_1', particles=[P.e_plus, P.e_minus, P.mu_plus, P.mu_minus], color=['1'], lorentz=[L.FFFF_LL], couplings={(0,0): C.GC_4F})
