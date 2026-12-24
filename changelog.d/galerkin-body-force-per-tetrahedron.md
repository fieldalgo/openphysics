# Added

## English

- `galerkin`: **a body force per tetrahedron in 3D elasticity.** `body_force_density` now takes one vector per tetrahedron `(T, 3)` besides one constant vector, at element order 1 and 2, curved elements included, so that a density that differs between regions times an acceleration can load a solid. A constant vector gives the same loads as before, to the bit. `tests/galerkin/test_body_force_per_tetrahedron.py` checks, at each order, that equal rows give the constant vector's solve to the bit, that two densities load a cube with its hand-computed weight within 1e-12, and that a wrong row count is refused. [3D elasticity](docs/packages/galerkin/elasticity3d.md).

## 한국어

- `galerkin`: **3D 탄성에서 사면체별 체적력.** `body_force_density`는 이제 일정한 벡터 하나 말고도 사면체마다 벡터 하나 `(T, 3)`을 받습니다. 요소 차수 1과 2(곡선 요소 포함)에서 쓸 수 있어, 영역마다 다른 밀도에 가속도를 곱한 값으로 고체에 하중을 줄 수 있습니다. 일정한 벡터는 전과 비트 단위로 같은 하중을 줍니다. `tests/galerkin/test_body_force_per_tetrahedron.py`는 차수마다 같은 행이 일정한 벡터의 풀이를 비트 단위로 주는지, 두 밀도가 정육면체에 손으로 계산한 무게를 1e-12 안에서 주는지, 행 수가 틀리면 거부하는지 확인합니다. [3D 탄성](packages/galerkin/elasticity3d.md).
