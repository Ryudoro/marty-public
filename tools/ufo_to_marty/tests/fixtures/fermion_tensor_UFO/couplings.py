from .object_library import Coupling
GC_DIP_L = Coupling(name='GC_DIP_L', value='complex(0,1)*kappa', order={'EFT': 1})
GC_DIP_R = Coupling(name='GC_DIP_R', value='complex(0,1)*complexconjugate(kappa)', order={'EFT': 1})
GC_PSL_L = Coupling(name='GC_PSL_L', value='complex(0,1)*yD', order={'EFT': 1})
GC_PSL_R = Coupling(name='GC_PSL_R', value='complex(0,1)*yD', order={'EFT': 1})
GC_G5 = Coupling(name='GC_G5', value='complex(0,1)*y5', order={'EFT': 1})
