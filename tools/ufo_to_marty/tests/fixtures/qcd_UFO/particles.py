from .object_library import Particle
from . import parameters as Param
q = Particle(pdg_code=5, name='q', antiname='q~', spin=2, color=3, mass=Param.Mq, width=Param.ZERO_WIDTH, texname='q', antitexname='qbar', charge=-1/3)
q__tilde__ = Particle(pdg_code=-5, name='q~', antiname='q', spin=2, color=-3, mass=Param.Mq, width=Param.ZERO_WIDTH, texname='qbar', antitexname='q', charge=1/3)
g = Particle(pdg_code=21, name='g', antiname='g', spin=3, color=8, mass=Param.ZERO, width=Param.ZERO_WIDTH, texname='g', antitexname='g', charge=0.0)
