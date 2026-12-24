from coupled import *
import radial19
def run(data,g):
    x,w,A,J,f=finite(data)
    V=[8,R('1.5'),R('1.5')]
    def pj(n):
        return sum(abs(x[s,n])*V[s] for s in range(3))
    def back(s,n):
        a=(g.get((s,n),R(0))+R('1e-7')).sqrt() if n<=8 else R(0)
        return a+2*(g[s,0]+R('1e-7')).sqrt()*pj(n)
    norms=[sum((back(s,k)**2 for k in range(19-abs(n),19)),R(0)).sqrt()/R(2).sqrt() for s,n in idx]+[R(0)]
    p=[sum(abs(A[i,j])*r for j,r in enumerate(norms)) for i in range(len(f))]
    c=dict(zip(idx,p))
    def mid(i):return i<len(idx) and abs(idx[i][1])>=10
    loss=sum(5*max(0,2-R('.1275')*abs(n))*sum(c[s,n] for s in range(3))**2 for n in ns if abs(n)>=10)
    forced=sum(p[i]*sum(abs(z)*p[j] for j,z in enumerate(row) if not mid(j)) for i,row in enumerate(J) if mid(i))
    cross=4*sum(pj(k) for k in range(10,19))*R(5).sqrt()*sum(c[s,n] for s,n in idx if abs(n)<10)
    print('energy losses',loss,forced,cross)
    check(loss<R('2e-5') and forced<R('1e-7') and cross<R('1e-8'))
    check(p[-1]<R('3e-7'))
    ai=[sum(abs(A[i,j]) for j in range(len(f))) for i in range(len(f))]
    def arr(a):
        return {k:a[i] for i,k in enumerate(idx)}
    cap=radial19.cap
    def stress(z):
        return 4*sum((cap[k]+pj(k))*R(5).sqrt()*sum(z[s,n] for s in range(3)) for n in range(1,19) for k in range(19-n,19))
    check(stress({k:abs(a) for k,a in x.items()})<R('1.71e-9'))
    check(stress(arr(ai))<R('.88'))
    for tab,um,sm in [(c,'1.71','.36'),(arr(ai),'123','58')]:
        check(sum(V[s]*tab[s,n] for s,n in idx)<R(um))
        check(R(5).sqrt()*sum(sum(tab[s,n] for s in range(3))**2 for n in ns).sqrt()<R(sm))
    # Extra Gauss error in the feedback norms squared
    check(2*R('3e16')*R('.09')**14/R.fac_ui(14)<R('1e-7'))
    check(w>R('.51'))
    check((w-R('6.1e-10'))/R.pi()>R('.16252196266'))
    check((w+R('6.1e-10'))/R.pi()<R('.16252196306'))
    radii()

def radii():
    alpha,beta=R('.00199'),R('.007')
    check(R('1.88')+R('.014')*R('4.514')*125/144+R('.03')<2)
    check(670*(R('.00452')/14**2+R('.00198')/R('12.8')**2)<R('.03'))
    check(670*R('.00017')/R('2.9')**2<R('.03'))
    check(19*(R('.1275')-beta)-R('2.28')>R('.009'))
    check(R('1.031')*((R('2e-5')+R('1e-7'))*9+R('1e-8')*23*3)<R('.001'))
    check(R('1.031')/alpha.sqrt()<24 and R('1.031')/beta<148)
    check((R.pi()/(2*alpha*beta)).sqrt()<337)
    E,G=R('6e-8'),R('2e-11')
    Y=R('3e-21')
    check(1/(19*beta).sqrt()<3)
    U=R('1.71')*3*E+123*G
    S=R('.36')*3*E+58*G
    W=R('3e-7')*3*E+30*G
    check(W<R('6.1e-10') and U<R('4e-7') and S+3*E<R('4.2')*E)
    finite_err=80*(S+3*E)**2+18*W*R(5).sqrt()*S+R('1e-14')
    check(R('4e-13')+finite_err<G and 2*finite_err<R('.6')*G)
    quad=U*(S+6*E)+337*E**2+6*Y*E
    high=24*(R('1.71e-9')+R('.88')*G+quad)+148*W*E
    check(high<R('.71')*E and 24*(R('.88')*G+2*quad)+296*W*E<R('.05')*E)
    # Inner mean map: same regular spectral cap as coupled.py
    check(R('8e7')*(Y+R('6e-23'))+R('2e6')*(3*E)**2<R('1e-6'))
    print('Projected solution: all time modes, contraction < .6, frequency/pi in (.16252196266,.16252196306)')

if __name__=='__main__':
    radial19.certify()
    data=jets('orbit80.npz')
    check(abs(force(*data)+R('1.321675577705'))<R('1e-12'))
    feedback={}
    run(coefficients(*data,feedback),feedback)
