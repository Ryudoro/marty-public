from .object_library import Lorentz
FFV_DIP_L = Lorentz(name='FFV_DIP_L', spins=[2,2,3], structure='Sigma(3,-1,2,-2)*ProjM(-2,1)*P(-1,3)')
FFV_DIP_R = Lorentz(name='FFV_DIP_R', spins=[2,2,3], structure='Sigma(3,-1,2,-2)*ProjP(-2,1)*P(-1,3)')
FFS_PSL_L = Lorentz(name='FFS_PSL_L', spins=[2,2,1], structure='PSlash(3,2,-1)*ProjM(-1,1)')
FFS_PSL_R = Lorentz(name='FFS_PSL_R', spins=[2,2,1], structure='PSlash(3,2,-1)*ProjP(-1,1)')
FFS_G5 = Lorentz(name='FFS_G5', spins=[2,2,1], structure='Gamma5(2,1)')
