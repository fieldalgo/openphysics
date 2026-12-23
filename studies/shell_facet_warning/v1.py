import numpy as np, held
from scipy.spatial.transform import Rotation
from indicators import chi, omega
from cases import grid
for name,m,h in (("H1",held.h1(100,16)[0],1/7.),("H8",held.h8_mesh(16)[0],.01)):
    a,w=chi(m.nodes,m.triangles,h),omega(m.nodes,m.triangles); x=m.nodes@Rotation.random(random_state=2).as_matrix().T+[3.,-7.,1.]
    b,v=chi(x*1e3,m.triangles,h*1e3),omega(x*1e3,m.triangles); print("V1",name,"chi",a["chi"],"rel %.1e"%abs(b["chi"]/a["chi"]-1),"omega",w,abs(v["omega"]-w["omega"]))
for name,t in (("flat",0),):
    m=grid(lambda q:np.stack([q[:,0],q[:,1],0*q[:,0]],1),(0,1),(0,1),8,8,"alt"); print("H6 flat",chi(m.nodes,m.triangles,.01))
# open box corner: two plates at 90 deg
m=grid(lambda q:np.stack([q[:,0],np.minimum(q[:,1],1),np.maximum(q[:,1]-1,0)],1),(0,1),(0,2),8,16,"alt"); print("H6 fold",chi(m.nodes,m.triangles,.01))
