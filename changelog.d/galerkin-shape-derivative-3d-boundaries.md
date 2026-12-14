# Added

## English

- `galerkin`: **shape derivatives of steady 3D heat take flux and convection boundaries.** `solve_steady_heat_3d(..., motion=MeshMotion(W, t))` no longer refuses `inward_heat_flux` and `convection` (constants per face tag); their terms move with the live triangles (area, flux load, Robin matrix, ambient load). Stretching a slab gives the closed-form dT/dL and dQ/dL within 1e-10, widening it dQ/dw = Q/w; Richardson differences agree within 1e-8 and closed-form direct sensitivities within 1e-12. One registered order check misses: the total convective rate's central differences give orders 1.996 and 2.301 (window [1.8, 2.2]) at the step nearest rounding (registered, not met: 2.301 > 2.2; not asserted). [3D steady heat](docs/packages/galerkin/shape_derivative.md#3d-steady-heat).

## 한국어

- `galerkin`: **3D 정상 열의 형상 미분이 열유속과 대류 경계를 받습니다.** `solve_steady_heat_3d(..., motion=MeshMotion(W, t))`가 더는 `inward_heat_flux`와 `convection`(면 태그마다 상수)을 거부하지 않습니다. 그 항은 live 삼각형과 함께 움직입니다(면적, 열유속 하중, Robin 행렬, 주변 하중). 슬래브를 늘리면 닫힌 꼴 dT/dL, dQ/dL과 1e-10 안에서, 폭을 늘리면 dQ/dw = Q/w로 맞고, Richardson 차분과 1e-8, 닫힌 꼴 직접 민감도와 1e-12 안에서 같습니다. 등록한 차수 검사 하나는 미달입니다. 대류 열류 합의 중앙 차분 차수가 반올림에 가장 가까운 걸음에서 1.996과 2.301입니다(창 [1.8, 2.2]; 등록 미달: 2.301 > 2.2, 단언하지 않음). [3D 정상 열](packages/galerkin/shape_derivative.md#3d-정상-열).
