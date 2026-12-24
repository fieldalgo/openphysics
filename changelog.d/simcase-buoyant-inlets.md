# Fixed

## English

- `simcase`: **an inlet temperature of `thermal.buoyant2d` and `thermal.transient_buoyant2d` no longer drains the solid beside it.** As in the conjugate kinds, the points an inlet shares with a solid were held at its temperature: of 200 W/m put into a copper plate, 161 W/m left there without a warning. An inlet on the fluid alone now leaves them free, and `W-INLET-TEMPERATURE` and `W-INLET-CONDUCTION` apply here too. **Results change** where a solid reaches such an inlet; no shipped example has one. [Buoyant flow](docs/packages/simcase/buoyant_flow.md#diagnostics-and-errors).
- `galerkin`: `solve_transient_buoyant_flow` takes `free_temperature_dofs`, the points of a tag that its `prescribed_temperature` does not hold.

## 한국어

- `simcase`: **`thermal.buoyant2d`와 `thermal.transient_buoyant2d`의 입구 온도가 옆 고체의 열을 더 이상 빼내지 않습니다.** 공액 종류처럼 입구가 고체와 공유하는 점이 입구 온도로 고정되어, 구리판에 넣은 200 W/m 가운데 161 W/m가 경고 없이 그곳으로 나갔습니다. 이제 유체에만 있는 입구는 이 점을 고정하지 않으며, `W-INLET-TEMPERATURE`와 `W-INLET-CONDUCTION`도 적용됩니다. 고체가 그런 입구에 닿는 문서는 **결과가 바뀝니다**. 제공하는 예제에는 없습니다. [부력 유동](packages/simcase/buoyant_flow.md#진단과-오류).
- `galerkin`: `solve_transient_buoyant_flow`가 `free_temperature_dofs`를 받습니다. 태그의 `prescribed_temperature`가 고정하지 않을 점입니다.
