from .object_library import Coupling
GC_HNL = Coupling(name='GC_HNL', value='complex(0,1)*gw*UeN/2**0.5', order={'QED': 1, 'NP': 1})
GC_HNL_CC = Coupling(name='GC_HNL_CC', value='complex(0,1)*gw*complexconjugate(UeN)/2**0.5', order={'QED': 1, 'NP': 1})
