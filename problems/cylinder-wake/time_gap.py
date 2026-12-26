"""Separate low-mode phase discrepancy and the energy in added harmonics."""
from gap import np, compare, check, B, matrices, values, rule
from tempfile import TemporaryDirectory
from pathlib import Path


def stats(name="eighth480.npz"):
    with np.load("refined480.npz") as previous,np.load(name) as data:
        x,t,z=data["x"],data["t"],data["jets"]
        check(np.array_equal(x,previous["x"]) and np.array_equal(t,previous["t"]))
        check(z.shape==(17,2,2,93,29))
        for k,f in enumerate(z):
            check(not f[:,((k+1)//2)%2,:,0].any())
    with TemporaryDirectory() as root:
        path=Path(root)/"low.npz"
        np.savez(path,x=x,t=t,jets=z[:13])
        mean,l,h=compare("refined480.npz",path,x[[0,-1]],refine=12)
    x,t=[list(map(B,map(float,grid))) for grid in (x,t)]
    weights=[wx*wt for _,wx in rule for _,wt in rule]
    energy=[B(0),B(0)]
    for i,(a,b) in enumerate(zip(x,x[1:])):
        A,D=matrices(a,b,a,b)
        for j,(c,d) in enumerate(zip(t,t[1:])):
            C,F=matrices(c,d,c,d)
            p,q=values(z[13:],i,j,A,D,C,F)
            for wt,u,v in zip(weights,p,q):
                weight=(b-a)*(d-c)*wt
                for k in (0,1):
                    energy[k]+=weight*sum(w*w for pair in (u,v) for w in pair[2*k:2*k+2])
    print("mean, low",mean,l,h)
    print("seven, eight, both",energy[0].sqrt(),energy[1].sqrt(),sum(energy).sqrt())
    print("full",(l*l+sum(energy)).sqrt(),(h*h+sum(energy)).sqrt())
    return mean,l,h,energy


if __name__=="__main__":
    m,l,h,e=stats()
    check(B(".00230079691")<m<B(".00230079692"))
    check(B(".01260924117")<l and h<B(".01260924118"))
    check(B(".01117140272")<e[0].sqrt()<B(".01117140273"))
    check(B(".00604885340")<e[1].sqrt()<B(".00604885341"))
    check(B(".01270389177")<sum(e).sqrt()<B(".01270389178"))
    check(B(".01789921309")<(l*l+sum(e)).sqrt() and (h*h+sum(e)).sqrt()<B(".01789921310"))
