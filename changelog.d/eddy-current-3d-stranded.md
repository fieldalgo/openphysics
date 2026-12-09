# Added

## English

- `galerkin`: **3D eddy currents: stranded coils and current drive (internal module).** `galerkin.eddy_current3d` takes `StrandedCoil` entries (a `sigma = 0` region with a given divergence-free current density per ampere and a DC resistance) next to voltage-driven solid conductors, solves each port once and returns the impedance matrix with every port current driven and `Y = Z^-1` with every port voltage driven, by algebra on the hybrid matrix (no bordered solve). Validated against an infinite solenoid with a conducting core (Bessel, delta/a 1 to 0.25, ≤ 9.5e-4) and a current transformer (frequency-independent mutual 1.7e-5, current-driven wire ≤ 3.2e-4); the toroid's own impedance meets its error bound (4.3e-3) but not its order bound. [3D eddy currents](docs/packages/galerkin/eddy_current_3d.md).

## 한국어

- `galerkin`: **3D 와전류: 연선 코일과 전류 구동(내부 모듈).** `galerkin.eddy_current3d`가 전압 구동 고체 도체와 함께 `StrandedCoil`(암페어당 발산 0 전류 밀도와 직류 저항을 가진 `sigma = 0` 영역)을 받아 포트마다 한 번 풀고, 혼합 행렬의 대수로 모든 포트 전류를 구동하는 임피던스 행렬과 모든 포트 전압을 구동하는 `Y = Z^-1`을 돌려줍니다(bordered 풀이 없음). 전도 코어가 있는 무한 솔레노이드(Bessel, delta/a 1~0.25, ≤ 9.5e-4)와 전류 변성기(주파수와 무관한 상호 1.7e-5, 전류 구동 도선 ≤ 3.2e-4)로 검증했습니다. 토로이드 자기 임피던스는 오차 기준(4.3e-3)은 충족하지만 차수 기준은 미달입니다. [3D 와전류](packages/galerkin/eddy_current_3d.md).
