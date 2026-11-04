from .object_library import Vertex
from . import particles as P
from . import couplings as C
from . import lorentz as L
V_1 = Vertex(name='V_1', particles=[P.q, P.q, P.D], color=['Epsilon(1,2,3)'], lorentz=[L.FFS_C_L], couplings={(0,0): C.GC_D})
V_2 = Vertex(name='V_2', particles=[P.qbar, P.qbar, P.Dbar], color=['EpsilonBar(1,2,3)'], lorentz=[L.FFS_C_R], couplings={(0,0): C.GC_DB})
