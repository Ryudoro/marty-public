from .object_library import Parameter
ZERO = Parameter(name='ZERO', nature='internal', type='real', value=0.0, texname='0')
Me = Parameter(name='Me', nature='external', type='real', value=0.000511, texname='m_e')
MN = Parameter(name='MN', nature='external', type='real', value=50.0, texname='M_N')
MW = Parameter(name='MW', nature='external', type='real', value=80.379, texname='M_W')
W0 = Parameter(name='W0', nature='internal', type='real', value=0.0, texname='0')
WN = Parameter(name='WN', nature='external', type='real', value=0.001, texname='W_N')
gw = Parameter(name='gw', nature='external', type='real', value=0.65, texname='g')
UeN = Parameter(name='UeN', nature='external', type='complex', value={'__complex__': [0.01, 0.0]}, texname='U_eN')
