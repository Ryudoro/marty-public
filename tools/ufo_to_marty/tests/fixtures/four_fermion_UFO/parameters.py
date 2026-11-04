from .object_library import Parameter
ZERO = Parameter(name='ZERO', nature='internal', type='real', value=0.0, texname='0')
Me = Parameter(name='Me', nature='external', type='real', value=0.000511, texname='m_e')
Mmu = Parameter(name='Mmu', nature='external', type='real', value=0.10566, texname='m_mu')
W0 = Parameter(name='W0', nature='internal', type='real', value=0.0, texname='0')
C4 = Parameter(name='C4', nature='external', type='complex', value={'__complex__': [1.0e-6, 2.0e-7]}, texname='C_4')
