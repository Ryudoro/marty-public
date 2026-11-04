from .object_library import Parameter
ZERO = Parameter(name='ZERO', nature='internal', type='real', value=0.0, texname='0')
Me = Parameter(name='Me', nature='external', type='real', value=0.000511, texname='m_e', lhablock='MASS', lhacode=[11])
ZERO_WIDTH = Parameter(name='ZERO_WIDTH', nature='internal', type='real', value=0.0, texname='0')
ee = Parameter(name='ee', nature='external', type='real', value=0.31333, texname='e')
eps = Parameter(name='eps', nature='external', type='real', value=0.01, texname='epsilon')
Mdp = Parameter(name='Mdp', nature='external', type='real', value=10.0, texname='M_Ap', lhablock='MASS', lhacode=[9900022])
Wdp = Parameter(name='Wdp', nature='external', type='real', value=0.01, texname='W_Ap', lhablock='DECAY', lhacode=[9900022])
