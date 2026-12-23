from lib import *
import sys
print("null: exact smooth field and r^2/3 sampled on two meshes; largest difference over range, linear / corrected")
L=[{"name":"cut","type":"rect","x":0,"y":0,"w":10,"h":10,"material":None}]   # void quadrant x>0,y>0 of (-10,10)^2
dom=(-10,10,-10,10)
def th(x):  # angle measured from the void face y>0 (x=0), going round 3pi/2
    a=np.arctan2(x[:,1],x[:,0])-np.pi/2; return np.mod(a,2*np.pi)
def ex(x): x=x*1e3; r=np.hypot(x[:,0],x[:,1]); a=th(x); a=np.where(a>1.5*np.pi+1e-6,0,a); return 300+r**(2/3)*np.sin(2/3*a)*10
def sm(x): x=x*1e3; return 300+10*np.sin(.3*x[:,0])*np.sinh(.3*x[:,1])/np.sinh(3)
ms={}
for h in (4,2,1,.5):
    t=time.time(); m=region_mesh(L,dom,h);ms[h]=m
    b=bnodes(m);D={int(i):float(v) for i,v in zip(b,ex(m.nodes[b]))}
    s=solve_steady_heat(m,thermal_conductivity=1.,prescribed_temperature=D);m.T=np.asarray(s.temperature);m.P=flux_peak(m,s.heat_flux)
    print("h",h,"tri",m.num_triangles,"err %.4f"%(abs(m.T-ex(m.nodes)).max()/np.ptp(m.T)),"peak %.4g at %s"%(m.P[0],(m.P[1]*1e3).round(3)),"%.1fs"%(time.time()-t))
for c,f in ((4,2),(2,1),(1,.5)):
    C,F=ms[c],ms[f];x=C.nodes
    r=[]
    for g in (sm,ex):
        for q in (False,True):
            a,o=transfer(F,g(F.nodes),x,q);r.append(abs(a[:,0]-g(x)).max()/np.ptp(g(F.nodes)))
    a=[abs(transfer(F,F.T,x,q)[0][:,0]-C.T).max()/np.ptp(F.T) for q in (False,True)]
    print(c,f,"null smooth %.4f %.4f  null r^2/3 %.4f %.4f | FE change %.4f %.4f | err coarse %.4f fine %.4f | peak growth %.3f (2^(1/3)=1.26)"%(*r,*a,abs(C.T-ex(x)).max()/np.ptp(C.T),abs(F.T-ex(F.nodes)).max()/np.ptp(F.T),F.P[0]/C.P[0]-1))
