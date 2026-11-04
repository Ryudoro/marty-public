from .object_library import Particle
from . import parameters as Param
e__minus__ = Particle(pdg_code=11, name='e-', antiname='e+', spin=2, color=1, mass=Param.Me, width=Param.ZERO_WIDTH, texname='e^-', antitexname='e^+', charge=-1.0, LeptonNumber=1)
e__plus__ = Particle(pdg_code=-11, name='e+', antiname='e-', spin=2, color=1, mass=Param.Me, width=Param.ZERO_WIDTH, texname='e^+', antitexname='e^-', charge=1.0, LeptonNumber=-1)
a = Particle(pdg_code=22, name='a', antiname='a', spin=3, color=1, mass=Param.ZERO, width=Param.ZERO_WIDTH, texname='A', antitexname='A', charge=0.0)
ap = Particle(pdg_code=9900022, name='ap', antiname='ap', spin=3, color=1, mass=Param.Mdp, width=Param.Wdp, texname="A'", antitexname="A'", charge=0.0)
