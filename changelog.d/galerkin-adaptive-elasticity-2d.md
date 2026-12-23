# Added

## English

- `galerkin`: adaptive 2D linear elasticity. `galerkin.adaptive_elasticity.solve_elasticity_adaptive` estimates the energy error of each P1 triangle in plane stress or plane strain, with several materials, tractions and body forces, and remeshes through the caller's mesher until the estimate meets a tolerance. On a re-entrant corner the error falls as N^-0.51 against N^-0.28 for uniform meshes, and the peak at a hole is 3.0015 (exact 3). The estimator matches scikit-fem forms to 1e-10. A stress at a singular point still has no limit. [Adaptive elasticity](docs/packages/galerkin/adaptive_elasticity.md).

## 한국어

- `galerkin`: 2D 적응 선형 탄성. `galerkin.adaptive_elasticity.solve_elasticity_adaptive`가 평면 응력·평면 변형에서 P1 삼각형마다 에너지 오차를 추정하고(여러 재료, 표면 하중, 체적력), 추정이 허용치에 들 때까지 호출자의 메시 생성기로 다시 메시한다. 오목한 모서리에서 오차가 균일 메시의 N^-0.28 대신 N^-0.51로 줄고, 구멍의 최대 응력비는 3.0015(정확값 3)다. 추정기는 scikit-fem 식과 1e-10으로 맞는다. 특이점의 응력은 여전히 수렴하지 않는다. [적응 탄성](packages/galerkin/adaptive_elasticity.md).
