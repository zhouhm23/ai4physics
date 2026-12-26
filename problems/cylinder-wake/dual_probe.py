"""Upper bound on the dual norm of a real first-harmonic velocity test."""
from pair_bound import np, B, check, table, coefficients, acb_mat, square, weights


def norm_bound(x,t,coeff,split):
    g=x if split==1 else [v for a,b in zip(x,x[1:]) for v in (a,(a+b)/2)]+[x[-1]]
    v,_=coefficients(coeff,len(g)-1)
    T=[table(t,j) for j in range(28)]
    wt=[u*v for u in weights for v in weights]
    total=B(0)
    for i in range(len(g)-1):
        X=table(g,i)
        h=g[i+1]-g[i]
        upper=(-2*g[i]).exp()
        for j,U in enumerate(T):
            phi=acb_mat([row[j:j+4] for row in v[i:i+4]])
            def op(a,b):
                return X[a]*phi*U[b].transpose()
            lap=op(2,0)+op(0,2)
            total+=h*(t[j+1]-t[j])*sum(w*square(l) for w,l in zip(wt,lap.entries()))*upper
    return total


if __name__=="__main__":
    with np.load("joined480.npz") as f,np.load("probe_pair.npz") as data:
        x,t=[list(map(B,map(float,f[key]))) for key in ("x","t")]
        for n,key in enumerate(("mass","defect"),1):
            print(n,norm_bound(x,t,data[key],n))
