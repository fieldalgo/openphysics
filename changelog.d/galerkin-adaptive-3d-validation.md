# Added

## English

- `galerkin`: the adaptive 3D steady heat solver is validated on a reentrant-edge problem, a sharp peak and the Fichera corner (against stored scikit-fem values): adaptive bisection recovers the optimal P1 rate (slopes -0.34 to -0.35 against the optimal -1/3), with the error estimate a steady 3.6 to 6.7 times the true error. [Validation](docs/packages/galerkin/adaptive3d.md#validation).

## 한국어

- `galerkin`: 3D 적응 정상 열 풀이를 재진입 모서리 문제, 뾰족한 봉우리, 피케라 모서리(scikit-fem 저장값 대비)에서 검증했습니다. 적응 이분이 P1 최적 수렴 차수를 되찾고(기울기 -0.34–-0.35, 최적 -1/3), 오차 추정은 실제 오차의 3.6–6.7배로 꾸준합니다. [검증](packages/galerkin/adaptive3d.md#검증).
