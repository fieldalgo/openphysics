from lib import *
from scipy.optimize import brentq
# exponents
w=1.5*np.pi
print("free-free 270:",[round(brentq(lambda l:np.sin(l*w)-s*l*np.sin(w),a,b),4) for s,a,b in ((-1,.5,.6),(1,.8,.99))])
print("clamped-clamped 270 (kappa 1.8 / 2.077):",[[round(brentq(lambda l:k*np.sin(l*w)-s*l*np.sin(w),a,b),4) for s,a,b in ((-1,.4,.7),(1,.67,.99))] for k in (1.8,2.7/1.3)])
def cf(w,k):
    f=lambda l:np.sin(l*w)**2-((k+1)**2/(4*k)-l*l*np.sin(w)**2/k)
    x=np.linspace(.02,1,1000);y=[f(a) for a in x];r=[brentq(f,x[i],x[i+1]) for i in range(999) if y[i]*y[i+1]<0];return np.round(r,4)
print("clamped-free 90,180,270 strain,stress:",[(cf(a*np.pi/2,1.8),cf(a*np.pi/2,2.7/1.3)) for a in (1,2,3)])
for d in (2.8,10,15,30,45): 
    W=np.pi+np.radians(d);print("free re-entrant turn",d,round(brentq(lambda l:np.sin(l*W)+l*np.sin(W),.5,.99999),4), "heat",round(180/(180+d),4))
E,nu=200e9,.3
def solve(m,D,tr): 
    s=solve_elasticity(m,youngs_modulus=E,poisson_ratio=nu,plane="stress",prescribed_displacement=D,traction=tr)
    v=vm(np.asarray(s.stress),nu,"stress");i=v.argmax();return s,v[i],np.asarray(m.nodes)[m.triangles[i]].mean(0)*1e3
def rep(name,make,hs,pt):
    print(name);p=None
    for h in hs:
        t=time.time();m=make(h);D={(int(a),c):0. for a in m.boundary["bottom"] for c in (0,1)}
        s,P,c=solve(m,D,{"right":[0,-1e6]});d=np.hypot(*(c-pt)) if pt is not None else 0
        u=np.asarray(s.displacement)
        msg="" if p is None else "growth %.3f slope %.3f nested %.2f uch %.4f"%(P/p[0]-1,np.log(P/p[0])/np.log(p[1]/d) if pt is not None and p[1]!=d else 0,
          (cKDTree(m.nodes).query(p[2].nodes)[0]<1e-9).mean(),np.linalg.norm(transfer(m,u,p[2].nodes)[0]-p[3],axis=1).max()/np.linalg.norm(u,axis=1).max())
        print("  h",h,"tri",m.num_triangles,"P %.4g at %s d %.3f"%(P,c.round(2),d),msg,"%.1fs"%(time.time()-t));p=(P,d,m,u)
sq=[{"name":"cut","type":"rect","x":0,"y":-10,"w":10,"h":10,"material":None}]
dom=(-10,10,-10,10)
rep("L bracket sharp, 1-lambda=.4555",lambda h:region_mesh(sq,dom,h),(4,2,1,.5),np.array([0,0.]))
def fil(r,n):  # void with rounded re-entrant corner at (0,0): centre (r,-r)
    a=np.linspace(np.pi,np.pi/2,n+1);pts=[[0,-10]]+[[r+r*np.cos(x),-r+r*np.sin(x)] for x in a]+[[10,0],[10,-10]]
    return [{"name":"cut","type":"polygon","points":[[round(float(q),9) for q in p] for p in pts],"material":None}]
for r in (2,.5):
    for n in (4,16): rep(f"fillet r={r} in {n} segments",lambda h:region_mesh(fil(r,n),dom,h),(4,2,1,.5),np.array([0,0.]))
