# Changed

## English

- `galerkin`: **the conjugate heat page states where P2 SUPG overshoots in flat cells and what to use instead.** In a heated channel with wall cells of aspect 1:50 to 1:2000 and the flow along them, P2 SUPG rises 28 to 58 % of the range above the wall temperature at the inlet corner (67 % at 1:100 in 3D). `ConjugateHeatResolutionWarning` (and `ConjugateHeat3DResolutionWarning`) now names that case, a cell more than 20 times longer along the flow than its height, and advises `element_order=1`, `stabilization="none"` or cells of aspect 1:20 or less instead of quadratic elements. The SUPG parameter is not changed: two changed forms were tried and lost accuracy elsewhere. [Conjugate heat transfer](docs/packages/galerkin/conjugate_heat.md#limits).

## 한국어

- `galerkin`: **공액 열전달 페이지가 P2 SUPG가 납작한 셀에서 넘치는 곳과 대신 쓸 것을 적습니다.** 벽 셀 가로세로비 1:50–1:2000에 유동이 그 셀을 따라 흐르는 가열 수로에서, P2 SUPG는 입구 모서리에서 벽 온도보다 범위의 28–58 %(3D 1:100에서 67 %) 높아집니다. 이제 `ConjugateHeatResolutionWarning`(과 `ConjugateHeat3DResolutionWarning`)이 그 경우, 곧 흐름 방향으로 높이의 20배보다 긴 셀을 알리고, 2차 요소 대신 `element_order=1`, `stabilization="none"`, 또는 가로세로비 1:20 이하의 셀을 권합니다. SUPG 매개변수는 바꾸지 않습니다. 바꾼 꼴 두 가지를 시도했지만 다른 곳에서 정확도를 잃었습니다. [공액 열전달](packages/galerkin/conjugate_heat.md#한계).
