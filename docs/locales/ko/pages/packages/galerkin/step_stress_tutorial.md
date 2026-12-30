# 튜토리얼: STEP 파일에서 브래킷의 응력까지

[English](../../../../../packages/galerkin/step_stress_tutorial.md) | **한국어**

[문서 홈](../../index.md) · [역학](../../physics/mechanics.md)

L 브래킷을 구멍 두 개로 벽에 고정하고 선반에 100 N을 올립니다. 이 페이지는 STEP 파일에서 시작해 응력을 구하고 손계산으로
확인합니다. pip으로 설치하는 galerkin, gmshio, Gmsh만 필요합니다. Studio의
[CAD 경로](../simcase/cad_imported_part_guide.md)도 STEP 파일을 읽지만, `pip install "openphysics[cad]"`가 설치하는 CAD worker와 meshloom이 필요합니다.

```bash
python -m pip install "gmsh<5"
```

Gmsh에는 자체 라이선스(GPL)가 있고, gmshio는 이를 별도 프로그램으로 실행합니다([gmshio](../gmshio/overview.md)).

## 1. STEP 파일

자기 부품을 쓰면 됩니다. 이 페이지를 그대로 따라 하려면 아래를 `make_bracket.geo`로 저장하고 `gmsh -0 make_bracket.geo`를
실행하세요. `bracket.step`이 만들어집니다.

```text
// your CAD system writes this file; here Gmsh does: an L bracket, 6 mm thick, with two 8 mm holes
SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 60, 40, 6};
Box(2) = {0, 0, 0, 6, 40, 50};
BooleanUnion(3) = { Volume{1}; Delete; }{ Volume{2}; Delete; };
Cylinder(4) = {-1, 10, 38, 10, 0, 0, 4};
Cylinder(5) = {-1, 30, 38, 10, 0, 0, 4};
BooleanDifference(6) = { Volume{3}; Delete; }{ Volume{4, 5}; Delete; };
Save "bracket.step";
```

## 2. 면에 이름을 붙이고 메시하기

STEP 파일에는 지지와 하중의 이름이 없으므로 면의 위치로 이름을 붙입니다. 아래를 STEP 파일 옆에 `bracket.geo`로 저장합니다.

```text
SetFactory("OpenCASCADE");
Merge "bracket.step";                      // coordinates in mm
Mesh.MeshSizeMax = 3;

// faces wholly inside a box {xmin, ymin, zmin, xmax, ymax, zmax}
holes() = Surface In BoundingBox {-1, 5, 33, 7, 35, 43};
shelf() = Surface In BoundingBox {5.9, -0.1, 5.9, 60.1, 40.1, 6.1};
free() = Surface {:};
free() -= holes();
free() -= shelf();

Physical Volume("bracket") = Volume {:};
Physical Surface("holes") = holes();
Physical Surface("shelf") = shelf();
Physical Surface("free") = free();         // every outer face needs exactly one name
```

부품과 면 번호를 보려면 `gmsh bracket.step`으로 STEP 파일을 엽니다. 면을 상자로 감싸기 어려우면 번호를 씁니다:
`holes() = {7, 8};`.

## 3. 풀고 확인하기

```python
import numpy as np
from galerkin import QuadraticMesh3D, from_mesher
from galerkin.elasticity3d import solve_elasticity_3d
from gmshio import generate, to_fem3d

fem = to_fem3d(generate("bracket.geo", dim=3))
print({name: len(faces) for name, faces in fem.boundary_faces.items()}, "faces")
print("size", np.ptp(fem.nodes, axis=0), "mm")
fem.nodes = fem.nodes * 1e-3                           # mm to m: the solver takes metres and cannot tell

linear = from_mesher(fem)
mesh = QuadraticMesh3D.from_mesh(linear)               # ten-node tetrahedra: good in bending
held = np.unique(mesh.lift_faces(linear.tagged_faces["holes"]))
load, area = 100.0, 0.054 * 0.040                      # N on the shelf's top face, m^2
result = solve_elasticity_3d(
    mesh, youngs_modulus=69e9, poisson_ratio=0.33,     # aluminium
    prescribed_displacement={(int(n), axis): 0.0 for n in held for axis in range(3)},
    traction={"shelf": (0.0, 0.0, -load / area)})

print("reaction", result.reaction_force.sum(axis=0).round(6), "N")
print("largest deflection", result.displacement[:, 2].min() * 1e3, "mm")

# check: bending stress of the shelf at x = 30 mm, against M y / I of a cantilever from there to its end
centre = linear.nodes[linear.tets].mean(axis=1)
slab = (abs(centre[:, 0] - 0.030) < 0.003) & (centre[:, 2] > 0.0045)
moment = load / 0.054 * 0.030**2 / 2
height = centre[slab, 2].mean() - 0.003
print("stress", result.stress[slab, 0, 0].mean() / 1e6, "MPa; beam", moment * height / (0.040 * 0.006**3 / 12) / 1e6, "MPa")
```

약 8초 걸리고 다음을 출력합니다(마지막 자리는 기계와 Gmsh 버전에 따라 다릅니다).

```text
{'holes': 112, 'shelf': 598, 'free': 2242} faces
size [60. 40. 50.] mm
reaction [  0.  -0. 100.] N
largest deflection -0.1465511977404454 mm
stress 2.3870369424840385 MPa; beam 2.3543324025278043 MPa
```

이 순서로 읽습니다.

1. **면.** 이름마다 면이 있어야 합니다. 없으면 2단계의 상자가 면을 놓친 것입니다.
2. **크기**가 밀리미터로 쓴 부품의 크기여야 합니다. 풀이는 미터를 받으며 틀려도 알 수 없습니다. `1e-3`을 빼면 길이 60 m인
   브래킷을 오류 없이 풉니다.
3. **반력**이 하중과 같아야 합니다. 단위가 틀리면 여기서는 100 MN이 나옵니다.
4. **선반 가운데의 응력**이 보 이론과 1.4 % 안에서 맞고, `MeshSizeMax = 2`면 0.5 % 안입니다.

## 4. 숫자를 쓰기 전에

- **10절점 사면체를 쓰세요.** `mesh` 대신 `linear`를 쓰면 같은 메시에서 4절점 요소가 0.147 mm 대신 0.089 mm를 주고 응력은
  15 % 낮습니다.
- **한 번 세분하세요.** `MeshSizeMax = 2`면 처짐이 0.2 % 바뀝니다.
- 날카로운 안쪽 모서리와 고정한 구멍 가장자리의 **최댓값은 읽지 마세요.** 그곳의 정확한 응력은 무한대라서 세분할 때마다
  커집니다. 필렛을 모델에 넣거나 두께만큼 떨어진 곳에서 읽으세요.
- **여기서는 구멍을 붙여 고정했습니다.** 나사보다 더 단단합니다.
