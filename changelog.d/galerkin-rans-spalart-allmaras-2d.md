# Added

## English

- `galerkin`: **2D steady RANS with the Spalart–Allmaras model.** `galerkin.rans.solve_rans_spalart_allmaras_2d` solves incompressible RANS with SA-neg (noft2) on Taylor–Hood triangles with a P2 working variable, per metre of depth. It uses SUPG on both equations, coupled Newton with exact element Jacobians and pseudo-transient continuation, and the exact distance to the wall edges (`wall_distance`). Results include the eddy viscosity, the wall shear stress and the skin-friction coefficient. Manufactured solutions converge at u 2.96, v 3.02, ν̃ 3.37 and p 2.65 with positive ν̃, and stay at or above order 2.6 across a sign change. The laminar flat plate matches Blasius within 1.2 %. **Limit:** the turbulent flat plate converges only on the coarsest mesh. On the next mesh it converges to reversed near-wall flow, so the registered turbulent checks T1–T5 and N1 are recorded as registered, not met. physmat adds `spalart_allmaras_working_variable` and `spalart_allmaras_source`. [2D RANS](docs/packages/galerkin/rans.md).

## 한국어

- `galerkin`: **Spalart–Allmaras 모델의 2D 정상 RANS.** `galerkin.rans.solve_rans_spalart_allmaras_2d`가 P2 작업 변수를 둔 Taylor–Hood 삼각형 위에서 SA-neg(noft2) 비압축성 RANS를 깊이 1 m당으로 풉니다. 두 방정식에 SUPG를 쓰고, 정확한 요소 Jacobian의 결합 Newton과 의사 과도 연속법, 벽 모서리까지의 정확한 거리(`wall_distance`)를 씁니다. 결과는 와점성, 벽 전단 응력, 표면 마찰 계수를 포함합니다. 양수 ν̃ 제작 해는 u 2.96, v 3.02, ν̃ 3.37, p 2.65 차수로 수렴하고, 부호가 바뀌는 경우에도 차수 2.6 이상을 지킵니다. 층류 평판은 Blasius와 1.2 % 안에서 맞습니다. **한계:** 난류 평판은 가장 성긴 격자에서만 수렴합니다. 다음 격자에서는 벽 옆 역류 해로 수렴하므로, 등록한 난류 검사 T1–T5와 N1은 «registered, not met»으로 기록합니다. physmat에 `spalart_allmaras_working_variable`과 `spalart_allmaras_source`가 추가됩니다. [2D RANS](packages/galerkin/rans.md).
