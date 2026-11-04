all_particles = []
all_parameters = []
all_couplings = []
all_lorentz = []
all_vertices = []

class Particle:
    def __init__(self, pdg_code, name, antiname, spin, color, mass, width,
                 texname, antitexname, charge, **opts):
        self.pdg_code = pdg_code
        self.name = name
        self.antiname = antiname
        self.spin = spin
        self.color = color
        self.mass = mass
        self.width = width
        self.texname = texname
        self.antitexname = antitexname
        self.charge = charge
        for key, value in opts.items():
            setattr(self, key, value)
        self.selfconjugate = name == antiname
        all_particles.append(self)

class Parameter:
    def __init__(self, name, nature, type, value, texname, **opts):
        self.name = name
        self.nature = nature
        self.type = type
        self.value = value
        self.texname = texname
        for key, value in opts.items():
            setattr(self, key, value)
        all_parameters.append(self)

class Coupling:
    def __init__(self, name, value, order):
        self.name = name
        self.value = value
        self.order = order
        all_couplings.append(self)

class Lorentz:
    def __init__(self, name, spins, structure):
        self.name = name
        self.spins = spins
        self.structure = structure
        all_lorentz.append(self)

class Vertex:
    def __init__(self, name, particles, color, lorentz, couplings):
        self.name = name
        self.particles = particles
        self.color = color
        self.lorentz = lorentz
        self.couplings = couplings
        all_vertices.append(self)
