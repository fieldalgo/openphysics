from e import *
import json,re,resource
from simcase import run
md=open('../grid2d/docs/packages/simcase/thermal_regions2d.md').read()
b=[x for x in re.findall(r"```json\n(.*?)```",md,re.S) if "three fins" in x][0]
R=[]
for h in (2,1,.5,.25):
    d=json.loads(b);d["mesh"]["element_size"]=f"{h} mm";r=run(Document.from_dict(d),verbose=False);T=np.asarray(r.temperature);R.append(T)
    print("sink h",h,len(r.mesh.triangles),"T %.5f %.5f spread %.4f rise over ambient %.3f"%(T.min(),T.max(),np.ptp(T),T.max()-298.15))
for n in (112,158,224,316):
    m=rectangle_mesh(1,1,n,n);t=time.time();s=solve_elasticity(m,youngs_modulus=1e9,poisson_ratio=.3,plane="stress",prescribed_displacement={(int(a),c):0. for a in m.boundary["left"] for c in (0,1)},traction={"right":[0,1e6]});a=time.time()-t
    t=time.time();solve_steady_heat(m,thermal_conductivity=1.,prescribed_temperature={int(a_):300. for a_ in m.boundary["left"]},heat_source_density=1.)
    print(2*n*n,"triangles elasticity %.1f s, heat %.1f s, peak MB"%(a,time.time()-t),resource.getrusage(resource.RUSAGE_SELF).ru_maxrss//1024)
for R_ in (10,100,1000): print("checkerboard",R_,round(4/np.pi*np.arctan(R_**-.5),4))
