"""Time-resolved enclosures for high harmonics in radius coordinates."""
from band_exterior import B, jets, check, trans, herm, deriv, hull
from flint import arb_mat

def controls(x,t,data,i,j):
    dx,dt=x[i+1]-x[i],t[j+1]-t[j]
    xi=x[i].union(x[i+1])
    r=xi.exp()
    angle=t[j].union(t[j+1])
    if i>=73:
        length=x[80]-x[73]
        z=(xi-x[73])/length
        f=lambda z:1-z**3*(10-15*z+6*z*z)
        chi=f((x[i]-x[73])/length).union(f((x[i+1]-x[73])/length))
        cp=-30*z*z*(1-z)**2/length
        cpp=-60*z*(1-z)*(1-2*z)/length**2
    rows=[]
    for k,y in enumerate(data):
        raw=[[B(float(y[l%3,m%3,i+l//3,j+m//3])) for m in range(6)] for l in range(6)]
        a=trans([herm(row,dx) for row in trans([herm(row,dt) for row in raw])])
        ax=trans(deriv(trans(a),dx))
        at=deriv(a,dt)
        p,q=hull(ax),hull(at)
        pp,pq,qq=hull(deriv(trans(ax),dx)),hull(deriv(ax,dt)),hull(deriv(at,dt))
        first=pq-q
        second=(qq-pp)/2+p
        spin=(pp+qq)/2
        if i>=73:
            st,ct=(angle.sin(),angle.cos()) if k==0 else (B(0),B(0))
            rp,rq=p-r*st,q-r*ct
            mid=sum(sum(v*coef for v,coef in zip(row,(1,5,10,10,5,1)))*c
                    for row,c in zip(a,(1,5,10,10,5,1)))/1024
            if not k:
                mid-=((x[i]+x[i+1])/2).exp()*((t[j]+t[j+1])/2).sin()
            dif=mid+B(0,((dx*abs(rp)+dt*abs(rq))/2).upper())
            first=chi*first+cp*rq
            second=chi*second-cp*rp+(cp-cpp/2)*dif
            spin=chi*spin+cp*rp+cpp*dif/2
            p=chi*p+(1-chi)*r*st+cp*dif
            q=chi*q+(1-chi)*r*ct
        rows.append([p,q,first,second,spin])
    return rows

def phases(n):
    def row(j):
        a=2*B.pi()*j/n
        return [B(1)]+[z for k in range(1,9) for z in (2*(k*a).cos(),-2*(k*a).sin())]
    return arb_mat([row(j) for j in range(n)])

def information(rows,grid,r):
    h2=(2*B.pi()/grid.nrows())**2/8
    eps=[h2*sum(2*((k+1)//2)**2*abs(row[d]).upper() for k,row in enumerate(rows))
         for d in range(5)]
    values=(grid*arb_mat(rows)).entries()
    for a in range(0,len(values),5):
        p,q,f,g,w=[abs(z).upper()+e for z,e in zip(values[a:a+5],eps)]
        yield (p*p+q*q)/r**2,(f*f+g*g)/r**4,w*w/r**4
