# Added

## English

- `galerkin`: **`CurvedMesh3D`, ten-node tetrahedra whose edges can follow a curved body**, for `solve_elasticity_3d`, `solve_thermoelasticity_3d` and `solve_steady_heat_3d(..., element_order=2)`. You give the position of every edge node; the mesh is accepted only when every element is proved not to fold. A uniform strain, a rotation, a uniform temperature gradient and free expansion are exact to rounding on any curved mesh. Halving the elements of a tube under pressure divides the error of the pressure's work by 13, against 4 with straight edges. It is a type of its own, so solvers that integrate straight elements refuse it. Results on `Mesh3D` and `QuadraticMesh3D` are unchanged, bit for bit. Studio does not use it yet.

## 한국어

- `galerkin`: **변이 둥근 물체를 따라갈 수 있는 10절점 사면체 `CurvedMesh3D`를 추가했습니다.** `solve_elasticity_3d`, `solve_thermoelasticity_3d`, `solve_steady_heat_3d(..., element_order=2)`에서 씁니다. 모든 변 절점의 위치를 주며, 어떤 요소도 접히지 않음이 증명될 때만 메시를 받습니다. 균일 변형률, 회전, 균일한 온도 기울기, 자유 팽창은 어떤 곡선 메시에서도 반올림 수준으로 정확합니다. 압력을 받는 관의 요소를 절반으로 줄이면 압력이 한 일의 오차가 13배 줄어듭니다(곧은 변은 4배). 별도의 형이므로 곧은 요소로 적분하는 솔버는 이 메시를 거부합니다. `Mesh3D`와 `QuadraticMesh3D`의 결과는 비트까지 그대로입니다. Studio는 아직 쓰지 않습니다.
