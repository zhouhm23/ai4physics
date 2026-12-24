from nineteen import information, controls, phases, B, arb_mat, check, jets, herm

def lift(h):
    return arb_mat([herm([int(m==l) for l in range(6)],h) for m in range(6)]).transpose()

def dd(h):
    # Degree-elevated derivative.
    return arb_mat([[(k*((k==j)-(k-1==j))+(5-k)*((k+1==j)-(k==j)))/h
                      for j in range(6)] for k in range(6)])

def near(x,t,data,i,j,grid):
    dx,dt=x[i+1]-x[i],t[j+1]-t[j]
    X,T=lift(dx),lift(dt).transpose()
    D,F=dd(dx),dd(dt).transpose()
    source=[]
    for y in data:
        raw=arb_mat([[B(float(y[l%3,m%3,i+l//3,j+m//3])) for m in range(6)] for l in range(6)])
        a=X*raw*T
        p,q=D*a,a*F
        pp,qq=D*p,q*F
        source.append((p,q,p*F-q,(qq-pp)/2+p,(pp+qq)/2))
    c=[[v.entries() for v in row] for row in source]
    mx=B(0)
    for idx in range(36):
        rows=[[v[idx] for v in row] for row in c]
        r=x[i].exp()*(1+2*dx*(idx//6)/5).sqrt()
        for u,s,w in information(rows,grid,r):
            g=((s+w/16).sqrt()+u*125/144).upper()
            if g>mx:mx=g
    return mx


def pivot(values):
    diag=None
    for x,dx,H in values:
        V=((B('2.28')-H)*(2*x.union(x+dx)).exp()/B('.018')).lower()
        if V>0:
            a=V.sqrt()
            c=a/(a*dx).tanh()
            g=a/(a*dx).sinh()
        elif V<0:
            a=(-V).sqrt()
            check(a*dx<3)
            c=a/(a*dx).tan()
            g=a/(a*dx).sin()
        else:
            c=g=1/dx
        if diag is None:
            diag=c
        else:
            check(diag+c>0)
            diag=(c-g*g/(diag+c)).lower()
    check(diag>0)
    return diag


cap=list(map(B,['0','.365','.071','.048','.015','.008','.0033','.0017','.00074']))+[B(0)]*10

def certify():
    x,t,data=jets('orbit80.npz')
    grid=phases(32)
    minimum=B(100)
    maximum=B(0)
    local=B(0)
    for j in range(68):
        vals=[]
        for i in range(12):
            dx=x[i+1]-x[i]
            H=near(x,t,data,i,j,grid)
            vals.append((x[i],dx,H))
        minimum=min(minimum,pivot(vals).lower())
        for i in range(12,80):
            coeff=controls(x,t,data,i,j)
            H=max(((s+w/16).sqrt()+u*125/144).upper()
                  for u,s,w in information(coeff,grid,x[i].exp()))
            if (24<=i<36 and j<14) or (57<=i<73 and j<18):
                local=max(local,H)
                for k in range(1,9):
                    check(sum(abs(z).upper()**2 for row in coeff[2*k-1:2*k+1] for z in row[:2])<(cap[k]*x[i].exp())**2)
            maximum=max(maximum,H)
    print('last pivot, outer H, patch H',minimum,maximum,local,flush=True)
    check(maximum<B('2.28') and local<B('1.88'))

if __name__=='__main__':
    certify()
