import numpy as np, time
from scipy.spatial import cKDTree
from simcase import Document
from simcase.thermal_regions import build_region_mesh_03
from galerkin import rectangle_mesh
from galerkin.thermal import solve_steady_heat
from galerkin.elasticity import solve_elasticity
def region_mesh(shapes, dom, h, bg=True, tags=None, controls=None):
    f=[dict(s) for s in shapes]
    comp={"dimension":"2d","length_unit":"mm","depth":None,"domain":dict(zip(("xmin","xmax","ymin","ymax"),dom)),
          "background":{"material":"m"},"features":f}
    if tags: comp["boundary_tags"]=tags
    mats={"m":{"thermal_conductivity":"1 W/(m K)"},"n":{"thermal_conductivity":"10 W/(m K)"}}
    used={"m"}|{s["material"] for s in f if s["material"]}
    d={"openphysics":"0.3","name":"p","geometry":{"version":1,"components":{"c":comp}},
       "materials":{k:v for k,v in mats.items() if k in used},
       "physics":{"heat":{"type":"thermal.steady2d","prescribed_temperature":{"left":"300 K"}}},
       "mesh":{"element_size":f"{h} mm"}}
    if controls: d["mesh"]["controls"]=controls
    doc=Document.from_dict(d); doc.validate()
    return build_region_mesh_03(doc)[0]
def bnodes(mesh):
    t=np.asarray(mesh.triangles); e=np.sort(np.vstack([t[:,[0,1]],t[:,[1,2]],t[:,[2,0]]]),1)
    u,c=np.unique(e,axis=0,return_counts=True); return np.unique(u[c==1])
def vm(s,nu,plane):
    z=nu*(s[:,0]+s[:,1]) if plane=="strain" else 0*s[:,0]
    return np.sqrt(.5*((s[:,0]-s[:,1])**2+(s[:,1]-z)**2+(z-s[:,0])**2)+3*s[:,2]**2)
def locate(mesh,x):
    p=np.asarray(mesh.nodes);t=np.asarray(mesh.triangles);c=p[t].mean(1)
    k=min(24,len(t));_,cand=cKDTree(c).query(x,k=k)
    best=np.full(len(x),-np.inf);tri=np.zeros(len(x),int);N=np.zeros((len(x),3))
    for j in range(k):
        q=p[t[cand[:,j]]];d=(q[:,1,0]-q[:,0,0])*(q[:,2,1]-q[:,0,1])-(q[:,2,0]-q[:,0,0])*(q[:,1,1]-q[:,0,1])
        l1=((x[:,0]-q[:,0,0])*(q[:,2,1]-q[:,0,1])-(q[:,2,0]-q[:,0,0])*(x[:,1]-q[:,0,1]))/d
        l2=((q[:,1,0]-q[:,0,0])*(x[:,1]-q[:,0,1])-(x[:,0]-q[:,0,0])*(q[:,1,1]-q[:,0,1]))/d
        L=np.stack([1-l1-l2,l1,l2],1);m=L.min(1);b=m>best
        best[b]=m[b];tri[b]=cand[b,j];N[b]=L[b]
    return tri,N,best
def transfer(mesh,u,x,quad=True):
    """fine field at x: linear, plus the recovered quadratic part (per region)"""
    p=np.asarray(mesh.nodes);t=np.asarray(mesh.triangles);u=np.asarray(u,float).reshape(len(p),-1)
    tri,N,out=locate(mesh,x);n=t[tri];lin=np.einsum('qi,qic->qc',N,u[n])
    if not quad: return lin,out
    q=p[t];d=(q[:,1,0]-q[:,0,0])*(q[:,2,1]-q[:,0,1])-(q[:,2,0]-q[:,0,0])*(q[:,1,1]-q[:,0,1])
    B=np.stack([q[:,[1,2,0],1]-q[:,[2,0,1],1],q[:,[2,0,1],0]-q[:,[1,2,0],0]],2)/d[:,None,None]
    g=np.einsum('tic,tid->tcd',u[t],B);reg=np.asarray(mesh.regions) if mesh.regions is not None else np.zeros(len(t),int)
    corr=np.zeros_like(lin)
    for r in np.unique(reg):
        s=reg==r;w=np.abs(d[s]);G=np.zeros((len(p),)+g.shape[1:]);W=np.zeros(len(p))
        for i in range(3):
            np.add.at(G,t[s][:,i],w[:,None,None]*g[s]);np.add.at(W,t[s][:,i],w)
        G/=np.maximum(W,1e-300)[:,None,None]
        k=np.flatnonzero(reg[tri]==r)
        if len(k): corr[k]=.5*np.einsum('qi,qicd,qid->qc',N[k],G[n[k]],x[k][:,None,:]-p[n[k]])
    return lin+corr,out
def flux_peak(mesh,q):
    m=np.linalg.norm(np.asarray(q),axis=1);i=int(m.argmax());return m[i],np.asarray(mesh.nodes)[np.asarray(mesh.triangles)[i]].mean(0)
