from .object_library import Particle
from . import parameters as Param
mu__minus__ = Particle(pdg_code=13, name='mu-', antiname='mu+', spin=2, color=1, mass=Param.Mmu, width=Param.W0, texname='mu^-', antitexname='mu^+', charge=-1.0)
mu__plus__ = Particle(pdg_code=-13, name='mu+', antiname='mu-', spin=2, color=1, mass=Param.Mmu, width=Param.W0, texname='mu^+', antitexname='mu^-', charge=1.0)
zprime = Particle(pdg_code=32, name='zp', antiname='zp', spin=3, color=1, mass=Param.MZp, width=Param.WZp, texname="Z'", antitexname="Z'", charge=0.0)
