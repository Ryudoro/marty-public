from .object_library import Vertex
from . import particles as P
from . import couplings as C
from . import lorentz as L
V_1 = Vertex(name='V_1', particles=[P.fplus, P.Fminus, P.A], color=['1'], lorentz=[L.FFV_DIP_L], couplings={(0,0): C.GC_DIP_L})
V_2 = Vertex(name='V_2', particles=[P.Fplus, P.fminus, P.A], color=['1'], lorentz=[L.FFV_DIP_R], couplings={(0,0): C.GC_DIP_R})
V_3 = Vertex(name='V_3', particles=[P.fplus, P.Fminus, P.S], color=['1'], lorentz=[L.FFS_PSL_L], couplings={(0,0): C.GC_PSL_L})
V_4 = Vertex(name='V_4', particles=[P.Fplus, P.fminus, P.S], color=['1'], lorentz=[L.FFS_PSL_R], couplings={(0,0): C.GC_PSL_R})
V_5 = Vertex(name='V_5', particles=[P.Fplus, P.Fminus, P.P], color=['1'], lorentz=[L.FFS_G5], couplings={(0,0): C.GC_G5})
