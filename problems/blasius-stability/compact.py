"""Bounds for the neutral search domain. Run in this directory."""
from fractions import Fraction as F
from skew import S, T, N, profile, require

def check():
    grid=profile()
    tail=N*(S//10**11)
    weights=[]
    for s in reversed(grid):
        tail+=s
        # S represents the scale, not the Blasius shear here.
        u=max(0,S-tail//N-1)
        w=u+S//8
        weights.append((s,w))
    history=total=0
    for s,w in reversed(weights):
        history+=(S*S+w-1)//w
        total+=(2*s*s*history+w-1)//w
    hs=F(total,(S*N)**2)
    require(hs+F(1,10**16)<4)
    print('Squared Hilbert-Schmidt bound <', int(10000*hs)+1, '/10000 plus tail')
    require(27*(302*F('.332058'))**2<256*F('5.71')**4)
    require(302*F('1.72078')>F('519.061'))
    require(F('.332058')<46*F('.0075'))
    # Complex neighborhood and tail constants
    eps=F(1,10**9)
    require(F('.0075')**2-3000*eps>F('.007')**2)
    require(F('.006')**(-2)<28000)
    require(F(1,9**2)+F(2,9**3)<F('.016'))
    require(4*F('.016')*28001<2000)
    require(F(1,9)+F(1,81)<F('.13'))
    require(4*F('.13')*30000<20000)
    print('Scalar checks passed.')

if __name__=='__main__':
    check()
