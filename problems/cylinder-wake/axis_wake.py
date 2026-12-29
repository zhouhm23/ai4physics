"""Centerline rectangle added to the four adjacent wake rectangles."""
from inner_wake import B,check,cell,rt,budget,evaluate


def center(n):
    largest=[B(0)]*6
    total=B(0)
    for i in range(n):
        x=500+250*B(2*i+1,1)/n
        local=B(0)
        for j in range(n):
            y=B(2*j+1,1)/n
            vals=cell(x,y,B("1.15"))
            largest=[max(a,b.abs_upper()) for a,b in zip(largest,vals)]
            local+=vals[0].abs_upper()*(((4-y*y)/4)**3/3).abs_upper().sqrt()
        total+=(4*local/n)**2
    cost=(total*500/n).sqrt()
    print("axis",largest,cost)
    _,xx,xy,yx,u,v=largest
    check(cost<B("2e-6") and u+v<B(".126"))
    check(xx<B(".00014") and xy+yx<B(".011"))
    check((xx+(xy+yx)/2)*B(".7")**2<B(".0125"))
    check(B(".22")**2*B("1.126")**2/(4*B(".011"))+B(".03")<B("1.83"))
    check(B(".00010249")+cost<B(".000112"))
    check(B(".7")<B("1.4")/rt)
    check((9*B("1.4")+B("1.126")+B(".018")*B("1.4"))*
          (B(".0056")+B(".0003")/B(".002").sqrt())<1)
    h=B("1e-18")
    S=B("4e-9")
    check(9*h*B("1.4")+2*B("1.126")*h+S*S+2*S*(B(".025")+B(".00504"))<B("1e-9"))


if __name__=="__main__":
    evaluate(96,B("1.15"))
    budget()
    center(48)
