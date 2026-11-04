from .object_library import Coupling
GC_D = Coupling(name='GC_D', value='complex(0,1)*yD', order={'NP': 1})
GC_DB = Coupling(name='GC_DB', value='complex(0,1)*complexconjugate(yD)', order={'NP': 1})
