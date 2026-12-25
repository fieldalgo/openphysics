# Changed

## English

- `galerkin`: **turbulent heat transfer marks both ends of a heated wall, refuses an inlet without a temperature and warns of partial inflow.** `wall_heat_flux_near_an_end` now marks the last three edges at either end of the tag (at a heated channel's inlet corner P1's recovered flux changes sign); a tag through which the flow only enters needs a prescribed temperature, and a tag with partial inflow issues `InflowWithoutInletValueWarning` with its share; the result has `flow_density_checked`. The page states P2 SUPG's overshoot in flat wall cells and the plate's leading-edge undershoot. [2D turbulent forced-convection heat transfer](docs/packages/galerkin/turbulent_heat.md).

## 한국어

- `galerkin`: **난류 열전달이 가열 벽의 양 끝을 표시하고, 온도 없는 입구를 거부하며, 일부 유입에 경고합니다.** `wall_heat_flux_near_an_end`가 이제 태그 양 끝의 마지막 세 변을 표시합니다(가열 수로의 입구 모서리에서는 P1의 복원 열유속이 부호를 바꿈). 유동이 들어오기만 하는 태그에는 온도를 지정해야 하고, 일부 유입이 있는 태그는 그 몫을 담은 `InflowWithoutInletValueWarning`을 냅니다. 결과에 `flow_density_checked`가 있습니다. 페이지에 납작한 벽 셀에서 P2 SUPG의 넘침과 평판 앞전의 모자람을 적었습니다. [2D 난류 강제 대류 열전달](packages/galerkin/turbulent_heat.md).
