import json,sys,numpy as np,cases,held
from probe import keep
from simcase.mechanics_mesh_check import displacement_change
for c in sys.argv[1:]:
    for rh in (100,400,1600):
        o={}
        for n in (12,24):
            m,r=getattr(cases,c)(rh,n,"one"); x=m.nodes; h=1/rh
            ex=np.c_[-.3*x[:,0]/h,x[:,1]/h,x[:,2]/h] if c=="c1" else .7/(2*h)*x/np.linalg.norm(x,axis=1)[:,None]
            o[n]=(m,keep["u"].copy(),displacement_change(x,keep["u"],x,ex,m.triangles))
        (a,ua,ea),(b,ub,eb)=o[12],o[24]; print(json.dumps(dict(case=c,rh=rh,e1=ea,e2=eb,change=displacement_change(a.nodes,ua,b.nodes,ub,b.triangles))),flush=True)
