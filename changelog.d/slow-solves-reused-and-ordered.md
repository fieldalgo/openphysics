# Changed

## English

- `galerkin`: **Several solves take a half to a tenth of their former time.** Their results change by rounding only.
  Seconds are of one processor core, before and after.
  - Large 3D electrostatic direct solves use the nested-dissection order (48,678 unknowns between concentric spheres: 73.5 to 10.4 s for the factor). Smaller and more slender meshes keep the previous factor.
  - `solve_richards` solves with its last factor again while iterative refinement reaches 1e-14, on 1,000 nodes or more.
  - 3D topology optimization with 5,000 free unknowns or more does the same by conjugate gradients, to a relative energy error of 1e-12 (48 × 16 × 8 with MMA: 174 to 124 s). [3D topology optimization](docs/packages/galerkin/topology_optimization3d.md).
  - Waveguide mode searches factor with diagonal pivots and check the factor by its backward error; a factor that fails is made as before.
  - `solve_stokes_3d(solver="minres")` solves with its complete velocity factor as it is; the iteration counts are the same.
  - The tangent of the solid in 2D fluid–structure interaction is in closed form instead of complex steps (about 20 times faster), and the convection matrices of the 3D Navier–Stokes solvers are matrix products (about 12 times).
  - The wall shear of 3D flow, compressible flow, the 3D thermoelectric solve and the `hx-pcg` iterations are faster with the same bits.

## 한국어

- `galerkin`: **여러 풀이의 시간이 절반에서 10분의 1로 줄었습니다.** 결과는 반올림만큼만 바뀝니다. 초는 프로세서 코어 하나로 잰 전과 후입니다.
  - 큰 3D 정전기 직접 풀이는 중첩 분할 순서를 씁니다(동심구 사이 미지수 48,678개의 분해: 73.5초에서 10.4초). 더 작거나 가늘고 긴 메시는 이전의 분해를 그대로 씁니다.
  - `solve_richards`는 절점이 1,000개 이상이면, 반복 보정이 1e-14에 이르는 동안 마지막 분해를 다시 씁니다.
  - 자유 미지수가 5,000개 이상인 3D 위상 최적화는 같은 일을 켤레 기울기법으로, 에너지의 상대 오차 1e-12까지 합니다(MMA로 48 × 16 × 8: 174초에서 124초). [3D 위상 최적화](packages/galerkin/topology_optimization3d.md).
  - 도파로 모드 탐색은 대각 피벗으로 분해하고 후진 오차로 확인합니다. 확인에서 떨어진 분해는 이전처럼 다시 합니다.
  - `solve_stokes_3d(solver="minres")`는 완전한 속도 분해를 그대로 써서 풉니다. 반복 횟수는 같습니다.
  - 2D 유체–구조 연성의 고체 접선은 복소 단계 대신 닫힌 식이고(약 20배 빠름), 3D Navier–Stokes 풀이의 대류 행렬은 행렬 곱입니다(약 12배).
  - 3D 유동의 벽 전단, 압축성 유동, 3D 열전 풀이, `hx-pcg` 반복은 비트를 그대로 두고 빨라졌습니다.
