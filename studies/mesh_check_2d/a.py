from lib import *
E,nu=200e9,.3
print("A cantilever 4x1 clamp left, shear right (plane stress), n across; lambda .7583 -> growth 1.182")
prev=None
for n in (4,8,16,32,64):
    m=rectangle_mesh(4,1,4*n,n);D={(int(a),c):0. for a in m.boundary["left"] for c in (0,1)}
    s=solve_elasticity(m,youngs_modulus=E,poisson_ratio=nu,plane="stress",prescribed_displacement=D,traction={"right":[0,1e6]})
    v=vm(np.asarray(s.stress),nu,"stress");i=v.argmax();c=m.nodes[m.triangles[i]].mean(0);u=np.linalg.norm(s.displacement,axis=1).max()
    print(n,"peak %.4g at %s umax %.5g"%(v[i],c.round(3),u),"" if prev is None else "growth %.3f uch %.3f"%(v[i]/prev[0]-1,1-prev[1]/u));prev=(v[i],u)
print("A2 uniaxial, clamp left"); prev=None
for n in (8,16,32,64):
    m=rectangle_mesh(1,1,n,n);D={(int(a),c):0. for a in m.boundary["left"] for c in (0,1)}
    s=solve_elasticity(m,youngs_modulus=E,poisson_ratio=nu,plane="stress",prescribed_displacement=D,traction={"right":[1e6,0]})
    v=vm(np.asarray(s.stress),nu,"stress");i=v.argmax();c=m.nodes[m.triangles[i]].mean(0)
    print(n,"%.4g"%v[i],c.round(3),"" if prev is None else "%.3f"%(v[i]/prev-1));prev=v[i]
print("B heat square, left fixed, top convection (log corner)"); prev=None
for n in (8,16,32,64,128):
    m=rectangle_mesh(1,1,n,n)
    s=solve_steady_heat(m,thermal_conductivity=1.,prescribed_temperature={int(a):400. for a in m.boundary["left"]},convection={"top":(2.,300.)})
    P,c=flux_peak(m,s.heat_flux);T=np.asarray(s.temperature)
    print(n,"%.5g"%P,c.round(3),"T %.4f..%.4f"%(T.min(),T.max()),"" if prev is None else "inc %.4g growth %.4f"%(P-prev,P/prev-1));prev=P
print("B2 heat square source, all sides fixed (finite)");prev=None
for n in (8,16,32,64):
    m=rectangle_mesh(1,1,n,n);D={int(a):300. for k in m.boundary.values() for a in k}
    s=solve_steady_heat(m,thermal_conductivity=1.,prescribed_temperature=D,heat_source_density=100.)
    P,c=flux_peak(m,s.heat_flux);print(n,"%.5g"%P,c.round(3),"" if prev is None else "%.4f"%(P/prev-1));prev=P
