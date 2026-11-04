from .object_library import Parameter
ZERO = Parameter(name='ZERO', nature='internal', type='real', value=0.0, texname='0')
Mq = Parameter(name='Mq', nature='external', type='real', value=0.1, texname='m_q')
MD = Parameter(name='MD', nature='external', type='real', value=100.0, texname='M_D')
W0 = Parameter(name='W0', nature='internal', type='real', value=0.0, texname='0')
yD = Parameter(name='yD', nature='external', type='complex', value={'__complex__': [0.1, 0.03]}, texname='y_D')
