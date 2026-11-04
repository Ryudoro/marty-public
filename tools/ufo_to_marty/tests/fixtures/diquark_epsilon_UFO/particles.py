from .object_library import Particle
from . import parameters as Param
q = Particle(pdg_code=9000001, name='q', antiname='q~', spin=2, color=3, mass=Param.Mq, width=Param.W0, texname='q', antitexname='\bar q', charge=2.0/3.0)
qbar = Particle(pdg_code=-9000001, name='q~', antiname='q', spin=2, color=-3, mass=Param.Mq, width=Param.W0, texname='\bar q', antitexname='q', charge=-2.0/3.0)
D = Particle(pdg_code=9000006, name='D', antiname='D~', spin=1, color=3, mass=Param.MD, width=Param.W0, texname='D', antitexname='D^*', charge=-4.0/3.0)
Dbar = Particle(pdg_code=-9000006, name='D~', antiname='D', spin=1, color=-3, mass=Param.MD, width=Param.W0, texname='D^*', antitexname='D', charge=4.0/3.0)
