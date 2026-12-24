"""Conservative scalar checks for the exterior Oseen complement."""
from band_exterior import B, check, jets
from flint import ctx
from pathlib import Path
import numpy as np

ctx.prec=160
x,t,y=jets(Path(__file__).with_name("orbit80.npz"))
check(x[80].exp()<41 and x[80]-x[73]>B('.3'))
check(all(B('.01')<b-a<B('.08') for grid in (x,t) for a,b in zip(grid,grid[1:])))
check(np.max(np.abs(y))<10**8)
# Bounds on the exterior field before the compact lifting
check(4*10**8*1000**3*33<10**20)
check(8*10**4*(10**20+41)+41<10**25)
check(10000*10**25<10**30)
check(84*(72*B('2.25')+10**30*3)<10**34)
mesh=B(2)**-320
check(4*2*32**2*10**31*mesh<B('.001'))
check(B('.0051')-B('.01')**2/B('.072')>B('.002'))
check(2*32/B('.99')<100)
check(32*B(2)**10<10**6)
# Compact test fields; mean velocity need not be in L2.
check(4*256*3200<10**7)
check(10**6*(3*10**7+3200+1)<10**14)
pi=B.pi()
check(50*B(36)**(B(3)/4)<1000)
check((6*pi)**(B(3)/5)<10)
check(100*B(24)**(B(2)/5)<1000)
check(1000*10**14+100*2*pi+1000*7<10**18)
check(10**18+10**16+10**8<10**20)
K=B(10)**20
r=B('1e-22')
check(K*(mesh*10**34+10**4*B("1e-50")+2*(r+B("1e-50"))**2)<r)
check(4*K*(r+B('1e-50'))<B('.05'))
print("Kernel estimate K <= 1e20, radius 1e-22, contraction < .05")
print("Uniform example, upper bound on the number of real tests:",74*(84*2**320)**2)

from wall_moment import force
check(abs(force(x,t,y)+B('1.321675577705'))<B('1e-12'))
r=B('.0001')
check((2*B('2.25')*132+75)*4*r+132*3*r*r<B('.32'))
a=B('.004')
check(8*(22+B('.02')*320)*a+192*a*a<1)
check(B(1764)**(B(1)/8)*B('.0015')<a)
print("Archived compact base excluded; wake L4 floor .004 R^(-1/8) if projected force >= 1")
