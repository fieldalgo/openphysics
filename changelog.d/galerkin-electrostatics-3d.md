# Added

## English

- `galerkin`: **3D electrostatics on P1 tetrahedra.** The new module `galerkin.electrostatics3d` is the 3D counterpart of `galerkin.electrostatics`, on a `Mesh3D` in metres.
  - `solve_electrostatics_3d(mesh, relative_permittivity, conductors, ground, free_charge_density, reference_electric_potential)` takes conductors as node sets, as in 2D, and returns `Electrostatics3DResult`: potential, field and flux density, stored energy in J, and nodal and conductor charges in C.
  - `capacitance_matrix_3d` gives the Maxwell matrix in F. It checks the charge route against the energy route to 1e-10 before symmetrising.
  - The permittivity is a scalar, a region table or one value per tetrahedron. It may be complex, ε′(1 + i tan δ) under exp(−iωt), and then gives a positive semidefinite loss matrix Im C. Both functions are NumPy only.

  Checks:
  - a layered plate exact to 1e-12;
  - the two-shell matrix's exact identities to 1e-10;
  - charge conservation with a free charge density;
  - scikit-fem on the same mesh to 1e-9.

  The 2D contract it follows: [Electrostatics](docs/packages/galerkin/electrostatics.md).

## 한국어

- `galerkin`: **P1 사면체 기반 3D 정전기.** 새 모듈 `galerkin.electrostatics3d`는 `galerkin.electrostatics`의 3D 대응으로, 미터 단위 `Mesh3D`를 받습니다.
  - `solve_electrostatics_3d(mesh, relative_permittivity, conductors, ground, free_charge_density, reference_electric_potential)`는 2D처럼 도체를 노드 집합으로 받고 `Electrostatics3DResult`를 반환합니다. 결과에는 전위, 전기장과 전속 밀도, J 단위 저장 에너지, C 단위 노드 전하와 도체 전하가 들어 있습니다.
  - `capacitance_matrix_3d`는 F 단위 Maxwell 행렬을 반환합니다. 대칭화하기 전에 전하 경로와 에너지 경로가 1e-10 이내로 맞는지 확인합니다.
  - 유전율은 스칼라, 영역 표, 사면체별 값 중 하나입니다. 복소수 ε′(1 + i tan δ)(exp(−iωt))도 받으며, 이때 손실 행렬 Im C는 양의 준정부호입니다. 두 함수 모두 NumPy만 지원합니다.

  검사:
  - 층상 평판 1e-12 이내 정확 일치
  - 두 껍질 행렬의 정확한 항등식 1e-10 이내
  - 자유 전하 밀도가 있을 때 전하 보존
  - 같은 메시의 scikit-fem과 1e-9 이내

  따르는 2D 계약: [정전기](packages/galerkin/electrostatics.md).
