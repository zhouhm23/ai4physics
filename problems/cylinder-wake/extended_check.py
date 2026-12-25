"""Compare matched archives with either the inner knots or the radius fixed."""
from gap import B, np, check, compare


if __name__=="__main__":
    with np.load("probe.npz") as a,np.load("extended_probe.npz") as b:
        x=a["x"]
        check(np.array_equal(x,b["x"][6:]))
    for name,end,l,m,u,v in [
        ("probe",24,".01055",".01056",".01516",".01518"),
        ("probe",46,".19447",".19448",".21988",".21989"),
        ("outer_probe",24,".00016",".00017",".00246",".00252"),
        ("outer_probe",46,".00139",".00140",".01057",".01061")]:
        mean,lo,hi=compare(name+".npz","extended_probe.npz",x[[0,end]])
        print(name,end,mean,lo,hi)
        check(B(l)<mean<B(m) and B(u)<lo and hi<B(v))
