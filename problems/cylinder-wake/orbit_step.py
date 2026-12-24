from steady import Grid, np, diags, splu, log, sys
N,M,R=map(int,sys.argv[1:4])
dt=float(sys.argv[4])
g=Grid(N,M,R)
u=None
for Re in [10,25,45,65,85,100]:
    u=g.steady(u,Re)
ops=[]
for k in [0,1]:
    J,_,w=g.system(u,100,bool(k))
    if not k: w[g.ends+g.n]=0
    if k:
        J=J.tolil()
        for j in g.outer[1:]:
            J[j,:g.n]=J[j,:g.n]-g.X[g.outer[0]]
        J=J.tocsc()
    J=J+diags(w*np.tile(np.maximum((g.r-.6*R)/(.4*R),0)**2*2,2))
    ops.append((splu(J+diags(1.5/dt*w)),w))
def non(v):
    h,z=np.split(v,2,axis=1)
    a=np.array([g.ops[k][0]@h[k] for k in [0,1]])
    b=np.array([g.ops[k][0]@z[k] for k in [0,1]])
    c=(g.Y@z.T).T
    d=(g.X@h.T).T
    return np.stack(((a*c-b*d).sum(0),(a*c[::-1]-b*d[::-1]).sum(0)))
v=np.zeros((2,len(u)))
v[1,:g.n]=.001*np.exp(-((g.r-1)**2))*(g.r-.5)**2
v[1,g.n:]=g.ops[1][1]@v[1,:g.n]
prev=v.copy()
f0=non(v)
hist=[]
id=np.argmin(abs(g.r-1.5)+np.tile(g.t,N+1))
for i in range(round(240/dt)):
    f=non(v)
    F=(2*v-.5*prev)/dt
    F[:,g.n:]-=(2*f-f0)/g.r**2
    prev,v=v,np.array([lu.solve(w*row) for (lu,w),row in zip(ops,F)])
    f0=f
    if i%round(15/dt)==0:
        log(i*dt,v[1,id],abs(v[:,:g.n]).max())
        if abs(v).max()>1e6 or not np.isfinite(v).all():break
    if i*dt>216: hist.append(v.copy())
if hist:np.savez(sys.argv[5],u=u,hist=np.array(hist))
