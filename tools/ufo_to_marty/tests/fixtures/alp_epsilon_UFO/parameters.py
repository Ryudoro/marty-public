from .object_library import Parameter
ZERO = Parameter(name='ZERO', nature='internal', type='real', value=0.0, texname='0')
MA = Parameter(name='MA', nature='external', type='real', value=10.0, texname='m_a')
WA = Parameter(name='WA', nature='internal', type='real', value=0.0, texname='0')
gAA = Parameter(name='gAA', nature='external', type='real', value=1.0e-3, texname='g_{a\gamma\gamma}')
