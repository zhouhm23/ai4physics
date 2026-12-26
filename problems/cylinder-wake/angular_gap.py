"""Interval comparisons with angular refinement on the wake sector."""
from gap import compare, B, np, check


def run():
    x=np.load("moment60.npz")["x"][[0,-1]]
    for u,r,a,b in [
        ("moment36",36,".00214004",".00476934"),
        ("moment48",48,".00214193",".00476874"),
        ("moment60",60,".00213850",".00476548"),
        ("angular36",48,".00502926",".00825085"),
        ("angular48",60,".00219359",".00416608")]:
        m,l,h=compare(u+".npz",f"angular{r}.npz",x,refine=12)
        print(u,r,m,l,h)
        check(B(a)<m<B(a)+B("1e-8") and B(b)<l and h<B(b)+B("1e-8"))


if __name__=="__main__":
    run()
