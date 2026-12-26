"""Radial high-frequency energy estimate for the inner spline."""
from wide_data import B,Z,I,arb_mat,acb_mat,check,data,evaluation,derivative,block
from wide_data import bern

tau=B(".22")
factor=tau*tau/B(".064")
cap=B("1.83")


def pivot(values):
    diag=None
    for a,b,H in values:
        dx=b-a
        V=((cap-H)*(2*a.union(b)).exp()/B(".016")).lower()
        if V>0:
            z=V.sqrt()
            c=z/(z*dx).tanh()
            g=z/(z*dx).sinh()
        elif V<0:
            z=(-V).sqrt()
            check(z*dx<3)
            c=z/(z*dx).tan()
            g=z/(z*dx).sin()
        else:
            c=g=1/dx
        if diag is None:
            diag=c
        else:
            check(diag+c>0)
            diag=(c-g*g/(diag+c)).lower()
    return diag


def vertex(x,t):
    r=x.exp()
    s,c=t.sin(),t.cos()
    return [(r-1/r)*s,(r-2+1/r)*c,2*(1-1/r)*c,(1-2/r)*s,s]


def bases(a,b,c,d):
    vertices=[vertex(u,v) for u in (a,b) for v in (c,d)]
    err=B(0,(((b-a)**2+(d-c)**2)*(b.exp()+2)/8).upper())
    return [[sum(f*g for f,g in zip(row,[(3-i)*(3-j),(3-i)*j,i*(3-j),i*j]))/9+err
             for row in zip(*vertices)] for i in range(4) for j in range(4)]


def phase(n):
    return arb_mat([[B(1)]+[u for k in range(1,17) for u in
                   (2*(2*k*j*B.pi()/n).cos(),-2*(2*k*j*B.pi()/n).sin())] for j in range(n)])


def height(u):
    p,q,f,g,w=u
    return ((f*f+g*g+tau*tau*w*w).sqrt()+factor*(p*p+q*q)).upper()


def point(rows,den,phases):
    m=rows[0]
    u=[abs(z).upper()+2*sum(abs(v).upper() for v in col)
       for z,col in zip(m,zip(*rows[1:]))]
    if height(u)<cap*den:return (height(u)/den).upper()
    mat=arb_mat([m]+[r for row in rows[1:] for r in
                       ([v.real for v in row],[v.imag for v in row])])
    step=2*B.pi()/phases.nrows()
    err=[step**2/4*sum(n*n*abs(v).upper() for n,v in enumerate(col,1))
         for col in zip(*rows[1:])]
    z=(phases*mat).entries()
    return max(((height([abs(v).upper()+e for v,e in zip(z[i:i+5],err)]))/den).upper()
               for i in range(0,len(z),5))


def controls(u,X,T,D,F):
    z=X*u*T
    p,q=D*z,z*F
    pp,qq=D*p,q*F
    return list(zip(*(v.entries() for v in (p,q,p*F-q,(qq-pp)/2+p,(pp+qq)/2))))


def certify():
    x,t,_,y,_=data()
    XX=list(map(acb_mat,evaluation(x)))
    TT=[acb_mat(T.transpose()) for T in evaluation(t)]
    DD=[acb_mat(derivative(b-a)) for a,b in zip(x,x[1:])]
    FF=[acb_mat(derivative(d-c).transpose()) for c,d in zip(t,t[1:])]
    phases=phase(32)
    worst=B(0)
    low=B(100)
    for j in range(54):
        c,d=t[j:j+2]
        vals=[]
        for i in range(178):
          pieces=5 if 40<=j<=46 and i<10 else 1
          for l in range(pieces):
            a,b=x[i:i+2]
            h=(b-a)/pieces
            a,b=a+l*h,a+(l+1)*h
            X=XX[i]
            D=DD[i]
            if pieces>1:
                A=arb_mat([bern(B(k)/3) for k in range(4)])
                S=A.inv()*arb_mat([bern((l+B(k)/3)/pieces) for k in range(4)])
                X=acb_mat(S)*X
                D=acb_mat(derivative(h))
            base=bases(a,b,c,d)
            fields=[controls(block(z,i,j),X,TT[j],D,FF[j]) for z in y]
            hs=[]
            for k,col in enumerate(zip(*fields)):
                m=[z.real+v for z,v in zip(col[0],base[k])]
                den=((2*a).exp()*(1+2*(k//4)*(b-a)/3)).lower()
                hs.append(point([m,*col[1:]],den,phases))
            H=max(hs)
            check(H<6)
            vals.append((a,b,H))
            if i>=16:worst=max(worst,H)
        p=pivot([(a,b,h) for a,b,h in vals if a<x[16]])
        low=min(low,p)
        check(p>3 and worst<cap)
        if j%5==0:print("j",j,p,"outer",worst,flush=True)


    print(low,worst)

if __name__=="__main__":
    certify()
