# Added

## English

- `galerkin`: **3D time-harmonic eddy currents on Nédélec tetrahedra (internal module).** `galerkin.eddy_current3d` solves the A*–V problem `curl(nu curl A) + j omega sigma A = -sigma V grad phi0` in `exp(+j omega t)` for voltage-driven solid conductors (terminals on flux walls) or an applied wall field, and returns the impedance matrix `Z = R + j omega L`, the loss and B. The gauge tree runs through air only; conductor edges are all unknowns. Validated against `refsol.eddy_current_3d` for a conducting sphere (a/delta 0.5 to 5), the Bessel impedance of a round wire with its 2D twin, the DC limit of 3D magnetostatics (≤ 1.3e-7) and scikit-fem (≤ 1.5e-11); a/delta = 3 meets its error bounds but not its order bound. Graded meshes stop near 2e5 complex unknowns on 16 GB. [3D eddy currents](docs/packages/galerkin/eddy_current_3d.md).

## 한국어

- `galerkin`: **Nédélec 사면체 위 3D 시간 조화 와전류(내부 모듈).** `galerkin.eddy_current3d`가 `exp(+j omega t)`로 A*–V 문제 `curl(nu curl A) + j omega sigma A = -sigma V grad phi0`를 전압 구동 고체 도체(자속 벽 위 단자)나 인가 벽 장에 대해 풀고 임피던스 행렬 `Z = R + j omega L`, 손실, B를 돌려줍니다. 게이지 트리는 공기만 지나고 도체 변은 모두 미지수입니다. 도체 구(a/delta 0.5~5)에서 `refsol.eddy_current_3d`, 둥근 도선의 Bessel 임피던스와 그 2D 짝, 3D 정자기의 직류 극한(≤ 1.3e-7), scikit-fem(≤ 1.5e-11)과 대조했습니다. a/delta = 3은 오차 기준은 충족하지만 차수 기준은 미달입니다. 등급 메시는 16 GB에서 복소 미지수 약 2e5까지입니다. [3D 와전류](packages/galerkin/eddy_current_3d.md).
