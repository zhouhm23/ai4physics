from wide_core import (data,acb_mat,arb_mat,evaluation,derivative,phase,bern,bases,
                       controls,block,check,B,cap,point)
import wide_core as core


def margin(vals,x,eps):
    diag=None
    for a,b,H in vals:
        dx=b-a
        ratio=1-eps/B(".016") if a<x[1] else (1-B('.0015')/B('.016') if a<x[2] else B(1))
        V=((cap-H)*(2*a.union(b)).exp()/(B(".016")*ratio)).lower()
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
        c*=ratio
        g*=ratio
        if diag is None:
            diag=c
        else:
            if not diag+c>0:return B(-100)
            diag=(c-g*g/(diag+c)).lower()
    return diag


def certify():
    x,t,_,y,_=data()
    XX=list(map(acb_mat,evaluation(x)))
    TT=[acb_mat(T.transpose()) for T in evaluation(t)]
    DD=[acb_mat(derivative(b-a)) for a,b in zip(x,x[1:])]
    FF=[acb_mat(derivative(d-c).transpose()) for c,d in zip(t,t[1:])]
    phases=phase(32)
    low=B(100)
    for j in range(54):
        c,d=t[j:j+2]
        vals=[]
        for i in range(16):
          pieces=6 if 39<=j<=47 and i<10 else 1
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
            core.factor=core.tau**2/(4*(B(".016")-B(".005")*(i==0)-B(".0015")*(i==1)))
            fields=[controls(block(z,i,j),X,TT[j],D,FF[j]) for z in y]
            hs=[]
            for k,col in enumerate(zip(*fields)):
                m=[z.real+v for z,v in zip(col[0],base[k])]
                den=((2*a).exp()*(1+2*(k//4)*(b-a)/3)).lower()
                hs.append(point([m,*col[1:]],den,phases))
            H=max(hs)
            check(H<7)
            vals.append((a,b,H))
        p=margin(vals,x,B(".005"))
        check(p>0)
        low=min(low,p)
    core.factor=core.tau**2/B(".064")
    print("min",low)

if __name__=="__main__":
    certify()
