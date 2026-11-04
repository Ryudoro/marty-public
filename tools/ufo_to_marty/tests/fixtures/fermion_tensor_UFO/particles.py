from .object_library import Particle
from . import parameters as Param
fminus = Particle(pdg_code=9000011, name='f-', antiname='f+', spin=2, color=1, mass=Param.Mf, width=Param.W0, texname='f^-', antitexname='f^+', charge=-1.0)
fplus = Particle(pdg_code=-9000011, name='f+', antiname='f-', spin=2, color=1, mass=Param.Mf, width=Param.W0, texname='f^+', antitexname='f^-', charge=1.0)
Fminus = Particle(pdg_code=9000013, name='F-', antiname='F+', spin=2, color=1, mass=Param.MF, width=Param.W0, texname='F^-', antitexname='F^+', charge=-1.0)
Fplus = Particle(pdg_code=-9000013, name='F+', antiname='F-', spin=2, color=1, mass=Param.MF, width=Param.W0, texname='F^+', antitexname='F^-', charge=1.0)
A = Particle(pdg_code=22, name='A', antiname='A', spin=3, color=1, mass=Param.ZERO, width=Param.W0, texname='A', antitexname='A', charge=0.0)
S = Particle(pdg_code=9000025, name='S', antiname='S', spin=1, color=1, mass=Param.MS, width=Param.W0, texname='S', antitexname='S', charge=0.0)
P = Particle(pdg_code=9000035, name='P', antiname='P', spin=1, color=1, mass=Param.MP, width=Param.W0, texname='P', antitexname='P', charge=0.0)
