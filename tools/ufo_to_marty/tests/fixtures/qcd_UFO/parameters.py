from .object_library import Parameter
ZERO = Parameter(name='ZERO', nature='internal', type='real', value=0.0, texname='0')
ZERO_WIDTH = Parameter(name='ZERO_WIDTH', nature='internal', type='real', value=0.0, texname='0')
Mq = Parameter(name='Mq', nature='external', type='real', value=4.18, texname='m_q', lhablock='MASS', lhacode=[5])
gs = Parameter(name='gs', nature='external', type='real', value=1.22, texname='g_s')
