from lib import *
from scipy.optimize import brentq
def root(w,k):
    f=lambda l:np.sin(l*w)**2-((k+1)**2/(4*k)-l*l*np.sin(w)**2/k);R=set()
    for a in np.linspace(.05,1.1,40):
        for b in np.linspace(0,.6,13):
            z=a+1j*b
            for _ in range(60):
                d=(f(z+1e-6)-f(z-1e-6))/2e-6
                if d==0: break
                z=z-f(z)/d
                if abs(z)>5: break
            if abs(z)<5 and abs(f(z))<1e-10 and .01<z.real<1.05 and z.imag>-1e-9: R.add((round(z.real,4),round(abs(z.imag),4)))
    return sorted(R)
for a in (90,135,180,270): print("clamped-free",a,"strain",root(np.radians(a),1.8),"stress",root(np.radians(a),2.7/1.3))
for k in (.1,10,1e3):   # inclusion of k in matrix 1, 90 deg
    g=lambda l:np.tan(l*.75*np.pi)+k*np.tan(l*np.pi/4);G=lambda l:k*np.tan(l*.75*np.pi)+np.tan(l*np.pi/4)
    r=[]
    for f in (g,G):
        x=np.linspace(.01,.999,4000);y=f(x);r+=[round(brentq(f,x[i],x[i+1]),4) for i in range(len(x)-1) if y[i]*y[i+1]<0 and abs(y[i])<5]
    print("heat, 90 deg inclusion k ratio",k,sorted(r))
E_,nu=200e9,.3
src=open('c.py').read();exec(src[src.index("def solve(m"):src.index("def rep(")].replace("E,","E_,"))
exec(src[src.index("def fil("):src.index("for r in (2")])
E=E_;dom=(-10,10,-10,10)
def loc(m,c):
    i=cKDTree(np.asarray(m.nodes)[m.triangles].mean(1)).query(c*1e-3)[1];q=np.asarray(m.nodes)[m.triangles[i]]*1e3
    return np.sqrt(abs((q[1,0]-q[0,0])*(q[2,1]-q[0,1])-(q[2,0]-q[0,0])*(q[1,1]-q[0,1]))*2/np.sqrt(3))
print("fillet .5/16, finer")
for h in (4,1,.25,.1):
    t=time.time();m=region_mesh(fil(.5,16),dom,h);D={(int(a),c):0. for a in m.boundary["bottom"] for c in (0,1)}
    s,P,c=solve(m,D,{"right":[0,-1e6]});print(h,m.num_triangles,"P %.4g local %.3f"%(P,loc(m,c)),"%.1fs"%(time.time()-t))
print("Kirsch-like, hole r=1 in 20x20 strip pulled in x (finite width; 3.0x expected)")
p=None
for h in (4,2,1,.5,.25):
    t=time.time();m=region_mesh([{"name":"hole","type":"circle","cx":0,"cy":0,"r":1,"material":None}],dom,h)
    D={(int(a),0):0. for a in m.boundary["left"]};a=m.boundary["left"];D[(int(a[np.argmin(m.nodes[a][:,1])]),1)]=0.
    s,P,c=solve(m,D,{"right":[1e6,0]});print(h,m.num_triangles,"P %.4g local %.3f at %s"%(P,loc(m,c),c.round(2)),"" if p is None else "%.3f"%(P/p-1),"%.1fs"%(time.time()-t));p=P
