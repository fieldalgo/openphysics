# Added

## English

- `galerkin`: the adaptive 2D steady heat solver is validated on three NIST adaptive-refinement benchmarks (reentrant corner, peak, wave front): adaptive meshes recover the optimal convergence rate (slope -0.50 to -0.52 for P1, -1.02 to -1.12 for P2, against -0.32 for uniform meshes on the corner), with the error estimate a steady 3.5 to 10 times the true error. [Validation](docs/packages/galerkin/adaptive2d.md#validation).

## 한국어

- `galerkin`: 2D 적응 정상 열 풀이를 NIST 적응 세분 기준 문제 셋(재진입 모서리, 봉우리, 파면)에서 검증했습니다. 적응 메시가 최적 수렴 차수를 되찾고(P1 기울기 -0.50–-0.52, P2 -1.02–-1.12; 모서리에서 균일 메시는 -0.32), 오차 추정은 실제 오차의 3.5–10배로 꾸준합니다. [검증](packages/galerkin/adaptive2d.md#검증).
