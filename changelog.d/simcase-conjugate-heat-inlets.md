# Fixed

## English

- `simcase`: **an inlet temperature of `thermal.conjugate2d` and `thermal.conjugate3d` no longer drains the solid beside it.** The points an inlet shares with a solid were held at the inlet's temperature: over a heated copper plate that line took 80 % of the heat out, on every mesh, and the plate's largest rise was 3 K instead of 12.4. An inlet on the fluid alone now leaves them free. **Results change** where a solid reaches such an inlet; of the shipped examples `published_conjugate_square_duct` has one: its Nusselt number is 3.623 instead of 3.657, for a published 3.608. The new warning `W-INLET-TEMPERATURE` reports an inlet where the elements beside the solid bring fluid at another temperature than the written one. [Inlets](docs/packages/simcase/conjugate_heat.md#inlets).
- `simcase`: `thermal.conjugate3d` on the layers route takes the side of one layer by its name, `<feature>.<layer>.domain.<x0|x1|y0|y1>`. The new warning **`W-INLET-CONDUCTION`** of both kinds says when an inlet's temperature conducts much of the heat, through a solid it also holds (as `left` does over a plate and a channel) or upstream through the fluid. A side that a selection with a temperature covers no longer raises `W-BACKFLOW-TEMPERATURE` in 2D.

## 한국어

- `simcase`: **`thermal.conjugate2d`와 `thermal.conjugate3d`의 입구 온도가 옆 고체의 열을 더 이상 빼내지 않습니다.** 입구가 고체와 공유하는 점이 입구 온도로 고정되었습니다. 가열한 구리판에서 그 선이 모든 메시에서 열의 80 %를 빼냈고, 판의 최대 상승은 12.4 K가 아니라 3 K였습니다. 이제 유체에만 있는 입구는 이 점을 고정하지 않습니다. 고체가 그런 입구에 닿는 문서는 **결과가 바뀝니다**. 제공하는 예제 가운데 `published_conjugate_square_duct`가 그렇습니다. 누셀트 수가 3.657에서 3.623으로 바뀌었고 문헌의 값은 3.608입니다. 고체 옆 요소에서 유체가 적은 온도와 다르게 들어오는 입구는 새 경고 `W-INLET-TEMPERATURE`가 알립니다. [입구](packages/simcase/conjugate_heat.md#입구).
- `simcase`: 층 경로의 `thermal.conjugate3d`가 층 하나의 옆면을 `<feature>.<layer>.domain.<x0|x1|y0|y1>` 이름으로 받습니다. 두 종류의 새 경고 **`W-INLET-CONDUCTION`**은 입구의 온도가 열의 큰 몫을 전도로 옮길 때 이를 알립니다. 판과 통로에 걸친 `left`처럼 함께 붙잡은 고체를 지나거나, 유체를 거슬러 흐르는 경우입니다. 온도가 있는 선택이 덮은 변은 2D에서 더 이상 `W-BACKFLOW-TEMPERATURE`를 내지 않습니다.
