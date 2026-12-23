from lib import *
from galerkin.mesh import Mesh
src=open('c.py').read();E,nu=200e9,.3
exec(src[src.index("def solve(m"):src.index("def rep(")]);exec(src[src.index("def fil("):src.index("for r in (2")])
dom=(-10,10,-10,10)
def split(m,circles=()):
    p=np.asarray(m.nodes);t=np.asarray(m.triangles);e=np.sort(np.vstack([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]),1)
    u,inv,cnt=np.unique(e,axis=0,return_inverse=True,return_counts=True);inv=inv.ravel();mid=p[u].mean(1)
    for (cx,cy,r) in circles:
        on=(abs(np.hypot(*(p[u]-[cx,cy]).transpose(2,0,1))-r)<1e-9*r).all(1)&(cnt==1);d=mid[on]-[cx,cy];mid[on]=[cx,cy]+d*r/np.hypot(*d.T)[:,None]
    N=len(p);n=len(t);a,b,c=N+inv[:n],N+inv[n:2*n],N+inv[2*n:]
    T=np.vstack([np.c_[t[:,0],a,c],np.c_[a,t[:,1],b],np.c_[c,b,t[:,2]],np.c_[a,b,c]])
    key={tuple(x):N+i for i,x in enumerate(u.tolist())}
    be={k:np.array([q for i,j in np.asarray(v).tolist() for q in ((i,key[min(i,j),max(i,j)]),(key[min(i,j),max(i,j)],j))]) for k,v in m.boundary_edges.items() if len(v)}
    reg=None if m.regions is None else np.tile(m.regions,4)
    return Mesh(np.vstack([p,mid]),T,{k:np.unique(v) for k,v in be.items()},be,regions=reg,region_names=m.region_names)
def clamp(m): return {(int(a),c):0. for a in m.boundary["bottom"] for c in (0,1)}
def pull(m):
    a=m.boundary["left"];D={(int(i),0):0. for i in a};D[(int(a[np.argmin(m.nodes[a][:,1])]),1)]=0.;return D
def pair(name,make,hs,bc,tr,circ=()):
    print(name)
    for h in hs:
        m=make(h);f=split(m,circ);t0=time.time();s,P,c=solve(m,bc(m),tr);t1=time.time();S,Q,k=solve(f,bc(f),tr);t2=time.time()
        d,e=np.hypot(*c),np.hypot(*k);u=np.asarray(s.displacement);U=np.asarray(S.displacement)[:len(u)]
        print("  h",h,m.num_triangles,"P %.4g -> %.4g growth %.3f at %s %s slope %.3f uch %.4f cost x%.1f"%(P,Q,Q/P-1,c.round(2),k.round(2),np.log(Q/P)/np.log(d/e) if d!=e else 0,np.linalg.norm(U-u,axis=1).max()/np.linalg.norm(S.displacement,axis=1).max(),(t2-t1)/(t1-t0)))
if __name__=="__main__":
    sq=[{"name":"cut","type":"rect","x":0,"y":-10,"w":10,"h":10,"material":None}];sh={"right":[0,-1e6]}
    pair("L sharp 1-lambda .4555",lambda h:region_mesh(sq,dom,h),(4,2,1,.5),clamp,sh)
    pair("fillet r .5/16 (peak near 3.4e7 at local .05)",lambda h:region_mesh(fil(.5,16),dom,h),(4,1,.5),clamp,sh)
    pair("fillet r .5/4",lambda h:region_mesh(fil(.5,4),dom,h),(4,1,.5),clamp,sh)
    H=[{"name":"hole","type":"circle","cx":0,"cy":0,"r":1,"material":None}]
    pair("hole polygon kept",lambda h:region_mesh(H,dom,h),(4,1,.5),pull,{"right":[1e6,0]})
    pair("hole, new nodes on the circle",lambda h:region_mesh(H,dom,h),(4,1,.5,.25),pull,{"right":[1e6,0]},[(0,0,1e-3)])
