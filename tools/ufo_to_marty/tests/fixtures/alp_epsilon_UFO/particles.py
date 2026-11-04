from .object_library import Particle
from . import parameters as Param
a = Particle(pdg_code=9000005, name='alp', antiname='alp', spin=1, color=1, mass=Param.MA, width=Param.WA, texname='a', antitexname='a', charge=0.0)
A1 = Particle(pdg_code=9000022, name='A1', antiname='A1', spin=3, color=1, mass=Param.ZERO, width=Param.WA, texname='A_1', antitexname='A_1', charge=0.0)
A2 = Particle(pdg_code=9000023, name='A2', antiname='A2', spin=3, color=1, mass=Param.ZERO, width=Param.WA, texname='A_2', antitexname='A_2', charge=0.0)
