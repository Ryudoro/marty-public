from .object_library import Particle
from . import parameters as Param
e_minus = Particle(pdg_code=11, name='e-', antiname='e+', spin=2, color=1, mass=Param.Me, width=Param.W0, texname='e^-', antitexname='e^+', charge=-1.0)
e_plus = Particle(pdg_code=-11, name='e+', antiname='e-', spin=2, color=1, mass=Param.Me, width=Param.W0, texname='e^+', antitexname='e^-', charge=1.0)
mu_minus = Particle(pdg_code=13, name='mu-', antiname='mu+', spin=2, color=1, mass=Param.Mmu, width=Param.W0, texname='mu^-', antitexname='mu^+', charge=-1.0)
mu_plus = Particle(pdg_code=-13, name='mu+', antiname='mu-', spin=2, color=1, mass=Param.Mmu, width=Param.W0, texname='mu^+', antitexname='mu^-', charge=1.0)
