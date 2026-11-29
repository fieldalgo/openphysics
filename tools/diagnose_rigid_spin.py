"""Inspect the nodal encoding of an exactly representable rigid spin plus one perturbation."""
import numpy as np
from galerkin._rigid_motion3d import RigidCoordinates
from galerkin.mesh3d import Mesh3D, box_mesh
box = box_mesh(.0625, .03125, .015625, 2, 2, 2)
skew = np.array([[1., .25, -.125], [.0625, 1., .125], [.0625, -.125, 1.]])
mesh = Mesh3D(box.nodes @ skew.T, box.tets.copy(), tagged_faces=box.tagged_faces)
spin = np.cross([1/64, -1/128, 3/256], mesh.nodes) + [1/2048, -1/1024, 3/2048]
p = np.zeros_like(spin)
p[13, 1] = 2.**-50
rc = RigidCoordinates(mesh, np.arange(spin.size))
print("pivots", rc.components[0][-1], "input reversible", np.array_equal(spin+p-spin, p))
elastic = (rc.encode((spin+p).ravel())-rc.encode(p.ravel()))[rc.elastic]
print("recovered deformation error", np.abs(elastic).max(), "contaminated dofs", np.count_nonzero(elastic))
