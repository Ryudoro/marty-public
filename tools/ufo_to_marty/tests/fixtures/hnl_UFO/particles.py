from .object_library import Particle
from . import parameters as Param
e__minus__ = Particle(pdg_code=11, name='e-', antiname='e+', spin=2, color=1, mass=Param.Me, width=Param.W0, texname='e^-', antitexname='e^+', charge=-1.0)
e__plus__ = Particle(pdg_code=-11, name='e+', antiname='e-', spin=2, color=1, mass=Param.Me, width=Param.W0, texname='e^+', antitexname='e^-', charge=1.0)
N = Particle(pdg_code=9900012, name='N', antiname='N', spin=2, color=1, mass=Param.MN, width=Param.WN, texname='N', antitexname='N', charge=0.0)
W__plus__ = Particle(pdg_code=24, name='W+', antiname='W-', spin=3, color=1, mass=Param.MW, width=Param.W0, texname='W^+', antitexname='W^-', charge=1.0)
W__minus__ = Particle(pdg_code=-24, name='W-', antiname='W+', spin=3, color=1, mass=Param.MW, width=Param.W0, texname='W^-', antitexname='W^+', charge=-1.0)
